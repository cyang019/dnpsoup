#include "dnpsoup.h"
#include "gtest/gtest.h"
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

namespace {
  namespace fs = std::filesystem;
  using nlohmann::json;
  using dnpsoup::InputPart;
  using dnpsoup::schemaErrors;

  const fs::path examples_dir = DNPSOUP_EXAMPLES_DIR;

  json load(const fs::path &path)
  {
    std::ifstream ifs(path);
    json js;
    ifs >> js;
    return js;
  }

  std::vector<fs::path> jsonFiles(const fs::path &dir)
  {
    std::vector<fs::path> files;
    for(const auto &entry : fs::recursive_directory_iterator(dir)){
      if(entry.is_regular_file() && entry.path().extension() == ".json"){
        files.push_back(entry.path());
      }
    }
    return files;
  }

  std::string joined(const std::vector<std::string> &errors)
  {
    std::string text;
    for(const auto &e : errors) text += "\n  " + e;
    return text;
  }

  // A small valid input to break in the tests below.
  json minimalInput()
  {
    return json::parse(R"({
      "spinsys": {
        "spins": {
          "1": {"type": "e", "x": 0, "y": 0, "z": 0, "t1": 0.001, "t2": 1e-6},
          "2": {"type": "H", "x": 3, "y": 3, "z": 5, "t1": 1, "t2": 0.001}
        },
        "interactions": [{"name": "hyperfine", "entries": {"id1": 1, "id2": 2}}],
        "irradiation": ["e"]
      },
      "pulseseq": {
        "increment": 1e-9,
        "components": {"mw": {"e": {"frequency": 1e6, "phase": 0, "offset": null}}},
        "sections": {"drive": {"type": "Pulse", "size": 8, "names": ["mw"]}},
        "sequence": ["drive"]
      },
      "settings": {
        "task": "Intensity",
        "acq": "H",
        "Magnet": {"b0": 9.34},
        "Gyrotron": {"em_frequency": 263e9},
        "Probe": {"mas_frequency": 0, "temperature": 100}
      }
    })");
  }
} // namespace

TEST(InputSchema, EveryFullExampleValidates)
{
  std::size_t checked = 0;
  for(const auto &path : jsonFiles(examples_dir)){
    const json js = load(path);
    if(!js.is_object() || !js.contains("spinsys") || !js.contains("pulseseq")
        || !js.contains("settings")){
      continue;
    }
    ++checked;
    std::vector<std::string> errors;
    for(const auto &[part, key] : {std::pair{InputPart::SpinSys, "spinsys"},
                                   std::pair{InputPart::PulseSeq, "pulseseq"},
                                   std::pair{InputPart::Settings, "settings"}}){
      const json &part_js = js.at(key);
      auto part_errors = schemaErrors(part,
          part == InputPart::SpinSys && part_js.contains("spinsys") ? part_js.at("spinsys")
          : part == InputPart::PulseSeq && part_js.contains("pulse_sequence")
            ? part_js.at("pulse_sequence") : part_js);
      errors.insert(errors.end(), part_errors.begin(), part_errors.end());
    }
    EXPECT_TRUE(errors.empty()) << path << joined(errors);
  }
  EXPECT_GT(checked, 1000u);
}

TEST(InputSchema, PartExamplesValidate)
{
  for(const auto &[dir, part] : {std::pair{"spinsys", InputPart::SpinSys},
                                 std::pair{"pulseseq", InputPart::PulseSeq}}){
    for(const auto &path : jsonFiles(examples_dir / dir)){
      json js = load(path);
      if(part == InputPart::SpinSys && js.contains("spinsys")) js = js.at("spinsys");
      if(part == InputPart::PulseSeq && js.contains("pulse_sequence")) js = js.at("pulse_sequence");
      const auto errors = schemaErrors(part, js);
      EXPECT_TRUE(errors.empty()) << path << joined(errors);
    }
  }
}

TEST(InputSchema, MinimalInputValidates)
{
  const json js = minimalInput();
  EXPECT_NO_THROW(dnpsoup::validateInput(js["spinsys"], js["pulseseq"], js["settings"]));
}

TEST(InputSchema, WrappedPartsAreUnwrapped)
{
  const json js = minimalInput();
  const json spinsys = {{"spinsys", js["spinsys"]}};
  const json pulseseq = {{"pulse_sequence", js["pulseseq"]}};
  EXPECT_NO_THROW(dnpsoup::validateInput(spinsys, pulseseq, js["settings"]));
}

TEST(InputSchema, EngineSpellingsAreAccepted)
{
  json js = minimalInput();
  js["spinsys"]["spins"]["1"] = json::parse(R"({"type": "E", "x": 0, "y": 0, "z": 0, "T1": 0.001})");
  js["spinsys"]["spins"]["2"]["type"] = "H1";
  js["pulseseq"]["sections"]["drive"]["type"] = "pulse";
  js["settings"].erase("Magnet");
  js["settings"]["b0"] = 9.34;
  EXPECT_TRUE(schemaErrors(InputPart::SpinSys, js["spinsys"]).empty());
  EXPECT_TRUE(schemaErrors(InputPart::PulseSeq, js["pulseseq"]).empty());
  EXPECT_TRUE(schemaErrors(InputPart::Settings, js["settings"]).empty());
}

TEST(InputSchema, UnknownKeyIsRejected)
{
  json js = minimalInput();
  js["settings"]["Probe"]["temperatur"] = 100;
  EXPECT_FALSE(schemaErrors(InputPart::Settings, js["settings"]).empty());
}

TEST(InputSchema, UppercaseInteractionNameIsRejected)
{
  json js = minimalInput();
  js["spinsys"]["interactions"].push_back(
      json::parse(R"({"name": "Scalar", "entries": {"id1": 1, "id2": 2, "value": 1}})"));
  EXPECT_FALSE(schemaErrors(InputPart::SpinSys, js["spinsys"]).empty());
}

TEST(InputSchema, EmptyScanSpinIsRejected)
{
  json js = minimalInput();
  js["settings"]["task"] = "scan1d";
  js["settings"]["eulers"] = json::array({json::object()});
  js["settings"]["task details"] = json::parse(
      R"({"type": "EmrLength", "name": "drive", "spin": "", "range": {"begin": 1, "end": 2, "step": 1}})");
  EXPECT_FALSE(schemaErrors(InputPart::Settings, js["settings"]).empty());
  js["settings"]["task details"].erase("spin");
  const auto errors = schemaErrors(InputPart::Settings, js["settings"]);
  EXPECT_TRUE(errors.empty()) << joined(errors);
}

TEST(InputSchema, RelaxationTimeSpelledTwiceIsRejected)
{
  json js = minimalInput();
  js["spinsys"]["spins"]["2"]["T1"] = 1;
  EXPECT_FALSE(schemaErrors(InputPart::SpinSys, js["spinsys"]).empty());
}

TEST(InputSchema, ErrorsAreListedInTheException)
{
  json js = minimalInput();
  js["settings"].erase("Magnet");
  js["spinsys"]["spins"]["2"]["type"] = "X";
  try{
    dnpsoup::validateInput(js["spinsys"], js["pulseseq"], js["settings"]);
    FAIL() << "expected InputError";
  }
  catch(const dnpsoup::InputError &e){
    const std::string what = e.what();
    EXPECT_NE(what.find("spinsys/spins/2/type"), std::string::npos) << what;
    EXPECT_NE(what.find("settings"), std::string::npos) << what;
  }
}
