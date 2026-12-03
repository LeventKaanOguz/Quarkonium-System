#include "api/value.hpp"

#include <charconv>
#include <cmath>
#include <cstdio>
#include <stdexcept>

namespace qgem::api {

namespace {
[[noreturn]] void bad(const std::string& what) {
  throw std::invalid_argument("json: " + what);
}

constexpr int kMaxDepth = 200;

struct Parser {
  const std::string& s;
  std::size_t i = 0;

  void space() {
    while (i < s.size() &&
           (s[i] == ' ' || s[i] == '\n' || s[i] == '\t' || s[i] == '\r'))
      ++i;
  }
  char peek() {
    space();
    if (i >= s.size()) bad("unexpected end of input");
    return s[i];
  }
  void expect(char c) {
    if (peek() != c)
      bad(std::string("expected '") + c + "' at offset " + std::to_string(i));
    ++i;
  }
  bool consume(char c) {
    if (peek() != c) return false;
    ++i;
    return true;
  }
  unsigned hex4() {
    if (i + 4 > s.size()) bad("truncated \\u escape");
    unsigned u = 0;
    const auto r = std::from_chars(s.data() + i, s.data() + i + 4, u, 16);
    if (r.ptr != s.data() + i + 4) bad("bad \\u escape");
    i += 4;
    return u;
  }
  static void utf8(std::string& o, unsigned u) {
    if (u < 0x80) {
      o += static_cast<char>(u);
    } else if (u < 0x800) {
      o += static_cast<char>(0xC0 | (u >> 6));
      o += static_cast<char>(0x80 | (u & 0x3F));
    } else if (u < 0x10000) {
      o += static_cast<char>(0xE0 | (u >> 12));
      o += static_cast<char>(0x80 | ((u >> 6) & 0x3F));
      o += static_cast<char>(0x80 | (u & 0x3F));
    } else {
      o += static_cast<char>(0xF0 | (u >> 18));
      o += static_cast<char>(0x80 | ((u >> 12) & 0x3F));
      o += static_cast<char>(0x80 | ((u >> 6) & 0x3F));
      o += static_cast<char>(0x80 | (u & 0x3F));
    }
  }
  std::string string() {
    expect('"');
    std::string o;
    while (true) {
      if (i >= s.size()) bad("unterminated string");
      const char c = s[i++];
      if (c == '"') return o;
      if (static_cast<unsigned char>(c) < 0x20) bad("control character");
      if (c != '\\') {
        o += c;
        continue;
      }
      if (i >= s.size()) bad("unterminated escape");
      const char e = s[i++];
      switch (e) {
        case '"':
        case '\\':
        case '/':
          o += e;
          break;
        case 'n':
          o += '\n';
          break;
        case 't':
          o += '\t';
          break;
        case 'r':
          o += '\r';
          break;
        case 'b':
          o += '\b';
          break;
        case 'f':
          o += '\f';
          break;
        case 'u': {
          unsigned u = hex4();
          if (u >= 0xD800 && u < 0xDC00) {
            if (s.compare(i, 2, "\\u") != 0) bad("lone surrogate");
            i += 2;
            const unsigned lo = hex4();
            if (lo < 0xDC00 || lo > 0xDFFF) bad("bad surrogate pair");
            u = 0x10000 + ((u - 0xD800) << 10) + (lo - 0xDC00);
          }
          utf8(o, u);
          break;
        }
        default:
          bad("unknown escape");
      }
    }
  }
  Value value(int depth) {
    if (depth > kMaxDepth) bad("nesting too deep");
    const char c = peek();
    if (c == '{') {
      ++i;
      Value o = Value::object();
      if (consume('}')) return o;
      do {
        std::string k = string();
        if (o.find(k)) bad("duplicate key " + k);
        expect(':');
        o.set(k, value(depth + 1));
      } while (consume(','));
      expect('}');
      return o;
    }
    if (c == '[') {
      ++i;
      Value a = Value::array();
      if (consume(']')) return a;
      do a.push(value(depth + 1));
      while (consume(','));
      expect(']');
      return a;
    }
    if (c == '"') return Value(string());
    if (s.compare(i, 4, "true") == 0) return i += 4, Value(true);
    if (s.compare(i, 5, "false") == 0) return i += 5, Value(false);
    if (s.compare(i, 4, "null") == 0) return i += 4, Value();
    if (c != '-' && (c < '0' || c > '9'))
      bad("unexpected character at offset " + std::to_string(i));
    double x = 0;
    const auto r = std::from_chars(s.data() + i, s.data() + s.size(), x);
    if (r.ec != std::errc()) bad("bad number at offset " + std::to_string(i));
    i = static_cast<std::size_t>(r.ptr - s.data());
    return Value(x);
  }
};

void quote(std::string& out, const std::string& s) {
  out += '"';
  for (char c : s) {
    if (c == '"' || c == '\\') {
      out += '\\';
      out += c;
    } else if (c == '\n') {
      out += "\\n";
    } else if (c == '\t') {
      out += "\\t";
    } else if (static_cast<unsigned char>(c) < 0x20) {
      char buf[8];
      std::snprintf(buf, sizeof buf, "\\u%04x", c);
      out += buf;
    } else {
      out += c;
    }
  }
  out += '"';
}
}  // namespace

Value Value::parse(const std::string& text) {
  Parser p{text};
  Value v = p.value(0);
  p.space();
  if (p.i != text.size()) bad("trailing characters");
  return v;
}

bool Value::boolean() const {
  if (type_ != Type::Bool) bad("expected true or false");
  return bool_;
}
double Value::number() const {
  if (type_ != Type::Number) bad("expected a number");
  return num_;
}
int Value::integer() const {
  const double x = number();
  if (x != std::floor(x) || std::abs(x) > 2e9) bad("expected an integer");
  return static_cast<int>(x);
}
const std::string& Value::str() const {
  if (type_ != Type::String) bad("expected a string");
  return str_;
}
const Value::Array& Value::items() const {
  if (type_ != Type::Array) bad("expected an array");
  return arr_;
}
const Value::Object& Value::members() const {
  if (type_ != Type::Object) bad("expected an object");
  return obj_;
}
const Value* Value::find(const std::string& key) const {
  for (const auto& [k, v] : members())
    if (k == key) return &v;
  return nullptr;
}
const Value& Value::at(const std::string& key) const {
  if (const Value* v = find(key)) return *v;
  bad("missing key \"" + key + "\"");
}
double Value::number(const std::string& key, double fallback) const {
  const Value* v = find(key);
  return v ? v->number() : fallback;
}
int Value::integer(const std::string& key, int fallback) const {
  const Value* v = find(key);
  return v ? v->integer() : fallback;
}
bool Value::boolean(const std::string& key, bool fallback) const {
  const Value* v = find(key);
  return v ? v->boolean() : fallback;
}
std::string Value::str(const std::string& key,
                       const std::string& fallback) const {
  const Value* v = find(key);
  return v ? v->str() : fallback;
}
Value& Value::set(const std::string& key, Value v) {
  if (type_ != Type::Object) bad("set on a non-object");
  for (auto& [k, old] : obj_)
    if (k == key) {
      old = std::move(v);
      return *this;
    }
  obj_.emplace_back(key, std::move(v));
  return *this;
}
Value& Value::push(Value v) {
  if (type_ != Type::Array) bad("push on a non-array");
  arr_.push_back(std::move(v));
  return *this;
}

void Value::write(std::string& out) const {
  switch (type_) {
    case Type::Null:
      out += "null";
      break;
    case Type::Bool:
      out += bool_ ? "true" : "false";
      break;
    case Type::Number: {
      if (!std::isfinite(num_)) {
        out += "null";
        break;
      }
      char buf[32];  // shortest form that reads back to the same double
      const auto r = std::to_chars(buf, buf + sizeof buf, num_);
      out.append(buf, r.ptr);
      break;
    }
    case Type::String:
      quote(out, str_);
      break;
    case Type::Array:
      out += '[';
      for (std::size_t i = 0; i < arr_.size(); ++i) {
        if (i) out += ',';
        arr_[i].write(out);
      }
      out += ']';
      break;
    case Type::Object:
      out += '{';
      for (std::size_t i = 0; i < obj_.size(); ++i) {
        if (i) out += ',';
        quote(out, obj_[i].first);
        out += ':';
        obj_[i].second.write(out);
      }
      out += '}';
      break;
  }
}
std::string Value::dump() const {
  std::string out;
  write(out);
  return out;
}

}  // namespace qgem::api
