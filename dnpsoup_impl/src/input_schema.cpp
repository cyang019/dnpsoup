#include "dnpsoup_core/input_schema.h"
#include "dnpsoup_core/errors.h"
#include "dnpsoup_schemas.h"
#include <jsoncons/json.hpp>
#include <jsoncons_ext/jsonschema/jsonschema.hpp>
#include <algorithm>
#include <map>
#include <set>
#include <sstream>
#include <system_error>

namespace dnpsoup {
  namespace {
    using jsoncons::jsonschema::validation_message;

    struct PartSchema {
      jsoncons::json text;
      jsoncons::jsonschema::json_schema<jsoncons::json> compiled;
      // Tagged unions (task, interaction name, section type): the property that
      // picks the branch, and the values it accepts.
      std::map<std::string, std::set<std::string>> discriminators;
    };

    void findDiscriminators(const jsoncons::json &node,
                            std::map<std::string, std::set<std::string>> &found)
    {
      if(node.is_object()){
        if(node.contains("discriminator")){
          const auto &d = node.at("discriminator");
          if(d.contains("propertyName") && d.contains("mapping")){
            auto &values = found[d.at("propertyName").as<std::string>()];
            for(const auto &member : d.at("mapping").object_range()){
              values.insert(std::string(member.key()));
            }
          }
        }
        for(const auto &member : node.object_range()) findDiscriminators(member.value(), found);
      }
      else if(node.is_array()){
        for(const auto &item : node.array_range()) findDiscriminators(item, found);
      }
    }

    PartSchema compile(const char *text)
    {
      const auto schema = jsoncons::json::parse(std::string(text));
      PartSchema part{schema, jsoncons::jsonschema::make_json_schema(schema), {}};
      findDiscriminators(schema, part.discriminators);
      return part;
    }

    const PartSchema& schemaFor(InputPart part)
    {
      static const PartSchema spinsys = compile(schema_text::spinsys);
      static const PartSchema pulseseq = compile(schema_text::pulseseq);
      static const PartSchema settings = compile(schema_text::settings);
      switch(part){
        case InputPart::SpinSys: return spinsys;
        case InputPart::PulseSeq: return pulseseq;
        case InputPart::Settings: return settings;
      }
      return settings;
    }

    const char* partName(InputPart part)
    {
      switch(part){
        case InputPart::SpinSys: return "spinsys";
        case InputPart::PulseSeq: return "pulseseq";
        case InputPart::Settings: return "settings";
      }
      return "input";
    }

    // The engine reads a spin system nested as {"spinsys": {...}} and a pulse
    // sequence nested as {"pulse_sequence": {...}}; check what it reads.
    const nlohmann::json& unwrap(const nlohmann::json &js, const char *key)
    {
      if(js.is_object() && js.find(key) != js.end()){
        return js.at(key);
      }
      return js;
    }

    // Turns jsoncons messages into readable lines. A failed oneOf lists the
    // errors of every branch; for a tagged union only the branch the input
    // chose is relevant.
    class Reporter {
    public:
      Reporter(const char *part, const PartSchema &schema, const jsoncons::json &instance)
        : m_part(part), m_schema(schema), m_instance(instance) {}

      void collect(const validation_message &msg)
      {
        const auto &details = msg.details();
        if(msg.keyword() == "not"){
          add(msg.instance_location().string(), describeNot(msg));
        }
        else if(details.empty()){
          add(msg.instance_location().string(), msg.message());
        }
        else if(msg.keyword() == "oneOf" || msg.keyword() == "anyOf"){
          collectAlternatives(msg);
        }
        else{
          for(const auto &d : details) collect(d);
        }
      }

      std::vector<std::string> lines() const { return m_lines; }

    private:
      void add(const std::string &location, const std::string &message)
      {
        std::string line = std::string(m_part) + location + ": " + message;
        if(std::find(m_lines.begin(), m_lines.end(), line) == m_lines.end()){
          m_lines.push_back(std::move(line));
        }
      }

      static std::string trimmed(std::string text)
      {
        while(!text.empty() && (text.back() == '.' || text.back() == ' ')) text.pop_back();
        return text;
      }

      // The schema forbids keys given together, e.g. {"not": {"required": ["t1", "T1"]}}.
      std::string describeNot(const validation_message &msg) const
      {
        std::error_code ec;
        const auto &rule = jsoncons::jsonpointer::get(
            m_schema.text, std::string(msg.schema_location().fragment()), ec);
        if(ec || !rule.is_object() || !rule.contains("required")) return msg.message();
        std::string keys;
        for(const auto &key : rule.at("required").array_range()){
          keys += (keys.empty() ? "" : ", ") + key.to_string();
        }
        return "give only one of " + keys;
      }

      // Which alternative (the index after the oneOf in the eval path) a detail belongs to.
      static std::string branchOf(const validation_message &parent, const validation_message &d)
      {
        const std::string prefix = parent.eval_path().string() + "/";
        const std::string path = d.eval_path().string();
        if(path.compare(0, prefix.size(), prefix) != 0) return "";
        return path.substr(prefix.size(), path.find('/', prefix.size()) - prefix.size());
      }

      void collectAlternatives(const validation_message &msg)
      {
        const std::string here = msg.instance_location().string();
        std::vector<std::string> order;
        std::map<std::string, std::vector<const validation_message*>> branches;
        std::set<std::string> rejected;
        std::string tag;
        for(const auto &d : msg.details()){
          const std::string b = branchOf(msg, d);
          if(branches.find(b) == branches.end()) order.push_back(b);
          branches[b].push_back(&d);
          for(const auto &[property, values] : m_schema.discriminators){
            (void)values;
            if((d.keyword() == "const" || d.keyword() == "enum")
                && d.instance_location().string() == here + "/" + property){
              rejected.insert(b);
              tag = property;
            }
          }
        }

        if(!tag.empty()){
          bool chosen = false;
          for(const auto &b : order){
            if(rejected.count(b)) continue;
            chosen = true;
            for(const auto *d : branches[b]) collect(*d);
          }
          if(!chosen) addUnknownTag(here, tag);
          return;
        }

        // A plain choice (e.g. Magnet or b0): say what each alternative is missing.
        std::string text = trimmed(msg.message());
        std::string sep = ": ";
        for(const auto &b : order){
          std::string alternative;
          for(const auto *d : branches[b]){
            alternative += (alternative.empty() ? "" : " and ") + trimmed(d->message());
          }
          text += sep + alternative;
          sep = "; or ";
        }
        add(here, text);
      }

      void addUnknownTag(const std::string &here, const std::string &tag)
      {
        std::error_code ec;
        const auto &value = jsoncons::jsonpointer::get(m_instance, here + "/" + tag, ec);
        std::string text = "unknown " + tag + (ec ? std::string() : " " + value.to_string())
                           + "; expected one of";
        std::string sep = " ";
        for(const auto &v : m_schema.discriminators.at(tag)){
          text += sep + v;
          sep = ", ";
        }
        add(here + "/" + tag, text);
      }

      const char *m_part;
      const PartSchema &m_schema;
      const jsoncons::json &m_instance;
      std::vector<std::string> m_lines;
    };
    std::vector<std::string> collectErrors(const char *part, const PartSchema &schema,
                                          const jsoncons::json &instance)
    {
      Reporter reporter(part, schema, instance);
      schema.compiled.validate(instance, [&](const validation_message &msg) {
          reporter.collect(msg);
          return jsoncons::jsonschema::walk_result::advance;
      });
      return reporter.lines();
    }

    void throwInputErrors(const std::vector<std::string> &errors)
    {
      if(errors.empty()) return;

      constexpr std::size_t max_listed = 20;
      std::ostringstream oss;
      oss << "Input does not match the DNPSOUP input schema (" << errors.size()
          << (errors.size() == 1 ? " problem" : " problems") << "):";
      for(std::size_t i = 0; i < errors.size() && i < max_listed; ++i){
        oss << "\n  " << errors[i];
      }
      if(errors.size() > max_listed){
        oss << "\n  ... and " << errors.size() - max_listed << " more";
      }
      throw InputError(oss.str());
    }
  } // namespace

  std::vector<std::string> schemaErrors(InputPart part, const nlohmann::json &part_js)
  {
    // nlohmann and jsoncons are separate JSON libraries: hand the document over as text.
    return collectErrors(partName(part), schemaFor(part), jsoncons::json::parse(part_js.dump()));
  }

  void validateInput(const nlohmann::json &spinsys_js,
                     const nlohmann::json &pulseseq_js,
                     const nlohmann::json &settings_js)
  {
    std::vector<std::string> errors;
    const auto addPart = [&](InputPart part, const nlohmann::json &js) {
      const auto part_errors = schemaErrors(part, js);
      errors.insert(errors.end(), part_errors.begin(), part_errors.end());
    };
    addPart(InputPart::SpinSys, unwrap(spinsys_js, "spinsys"));
    addPart(InputPart::PulseSeq, unwrap(pulseseq_js, "pulse_sequence"));
    addPart(InputPart::Settings, settings_js);
    throwInputErrors(errors);
  }

  void validateInput(const nlohmann::json &input)
  {
    static const PartSchema combined = compile(schema_text::dnpsoup_input);
    auto instance = jsoncons::json::parse(input.dump());
    if(instance.is_object()){
      for(const auto &[part, wrapper] : {std::pair{"spinsys", "spinsys"},
                                         std::pair{"pulseseq", "pulse_sequence"}}){
        if(instance.contains(part) && instance.at(part).is_object()
            && instance.at(part).contains(wrapper)){
          auto unwrapped = instance.at(part).at(wrapper);
          instance[part] = std::move(unwrapped);
        }
      }
    }
    throwInputErrors(collectErrors("input", combined, instance));
  }
} // namespace dnpsoup
