#ifndef DNPSOUP_INPUT_SCHEMA_H
#define DNPSOUP_INPUT_SCHEMA_H

#include "json.hpp"
#include <string>
#include <vector>

namespace dnpsoup {
  // The three parts of a simulation input, each with its own JSON Schema in schema/.
  enum class InputPart { SpinSys, PulseSeq, Settings };

  // Every way `part_js` differs from the schema for `part`, as
  // "<location>: <message>" lines. Empty when the part is valid.
  std::vector<std::string> schemaErrors(InputPart part, const nlohmann::json &part_js);

  // Checks the three parts as the engine reads them (after unwrapping a nested
  // "spinsys" or "pulse_sequence" object). Throws InputError listing the problems.
  void validateInput(const nlohmann::json &spinsys_js,
                     const nlohmann::json &pulseseq_js,
                     const nlohmann::json &settings_js);

  // Checks a combined document, including its top-level keys.
  void validateInput(const nlohmann::json &input);
} // namespace dnpsoup

#endif
