#include "ijedi/Io/utils/IndexedFieldNames.h"

#include <cctype>
#include <cstdio>
#include <string>
#include <vector>

#include "eckit/exception/Exceptions.h"

namespace ijedi {

namespace {
const char kIndex[] = "%k%";

// Position and width of the level placeholder "%l…%" in a value; false if there is none
bool findLevelPlaceholder(const std::string & value, size_t & pos, size_t & len) {
  for (size_t p = value.find("%l"); p != std::string::npos; p = value.find("%l", p + 1)) {
    size_t q = p + 1;
    while (q < value.size() && value[q] == 'l') ++q;
    if (q < value.size() && value[q] == '%') {
      pos = p;
      len = q + 1 - p;
      return true;
    }
  }
  return false;
}
}  // namespace

// -------------------------------------------------------------------------------------------------
bool isIndexedPattern(const std::string & key) {
  return key.find(kIndex) != std::string::npos;
}

// -------------------------------------------------------------------------------------------------
bool matchIndexedPattern(const std::string & pattern, const std::string & name, int & index) {
  const size_t p = pattern.find(kIndex);
  if (p == std::string::npos) return false;
  const std::string prefix = pattern.substr(0, p);
  const std::string suffix = pattern.substr(p + sizeof(kIndex) - 1);
  if (name.size() <= prefix.size() + suffix.size()) return false;
  if (name.compare(0, prefix.size(), prefix) != 0) return false;
  if (name.compare(name.size() - suffix.size(), suffix.size(), suffix) != 0) return false;
  const std::string digits = name.substr(prefix.size(),
                                         name.size() - prefix.size() - suffix.size());
  for (const char c : digits) {
    if (!std::isdigit(static_cast<unsigned char>(c))) return false;
  }
  if (digits.size() > 1 && digits[0] == '0') return false;
  index = std::stoi(digits);
  return index > 0;
}

// -------------------------------------------------------------------------------------------------
bool resolveIndexedFieldName(const eckit::Configuration & fieldIoNames, const std::string & name,
                             int nLevels, IndexedFieldName & resolved) {
  if (fieldIoNames.has(name)) return false;
  std::string match;
  for (const auto & key : fieldIoNames.keys()) {
    int index = 0;
    if (!isIndexedPattern(key) || !matchIndexedPattern(key, name, index)) continue;
    if (!match.empty()) {
      throw eckit::UserError("field io names: " + name + " matches both " + match + " and "
                             + key, Here());
    }
    match = key;
    resolved.index = index;
  }
  if (match.empty()) return false;

  const std::string value = fieldIoNames.getString(match);
  resolved.fileVars.clear();
  size_t pos = 0, len = 0;
  if (findLevelPlaceholder(value, pos, len)) {
    const int width = static_cast<int>(len) - 2;
    for (int l = 1; l <= nLevels; ++l) {
      char buf[32];
      std::snprintf(buf, sizeof(buf), "%0*d", width, l);
      resolved.fileVars.push_back(value.substr(0, pos) + buf + value.substr(pos + len));
    }
  } else {
    if (nLevels != 1) {
      throw eckit::UserError("field io names: " + name + " has " + std::to_string(nLevels)
                             + " levels but " + match + ": " + value + " gives one variable"
                             " (use a level placeholder, e.g. %lll%)", Here());
    }
    resolved.fileVars.push_back(value);
  }
  return true;
}

}  // namespace ijedi
