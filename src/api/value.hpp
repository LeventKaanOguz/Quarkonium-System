#pragma once
// A small JSON value with a strict parser and a writer: the request and
// response format of the engine (the C interface and every language binding).
#include <string>
#include <utility>
#include <vector>

namespace qgem::api {

class Value {
 public:
  enum class Type { Null, Bool, Number, String, Array, Object };
  using Array = std::vector<Value>;
  using Member = std::pair<std::string, Value>;
  using Object = std::vector<Member>;  ///< insertion order is kept

  Value() = default;
  Value(bool b) : type_(Type::Bool), bool_(b) {}
  Value(int x) : type_(Type::Number), num_(x) {}
  Value(long x) : type_(Type::Number), num_(static_cast<double>(x)) {}
  Value(unsigned long x) : type_(Type::Number), num_(static_cast<double>(x)) {}
  Value(double x) : type_(Type::Number), num_(x) {}
  Value(const char* s) : type_(Type::String), str_(s) {}
  Value(std::string s) : type_(Type::String), str_(std::move(s)) {}
  Value(Array a) : type_(Type::Array), arr_(std::move(a)) {}
  static Value object() {
    Value v;
    v.type_ = Type::Object;
    return v;
  }
  static Value array() { return Value(Array{}); }
  template <class It>
  static Value list(const It& xs) {
    Array a;
    for (const auto& x : xs) a.emplace_back(x);
    return Value(std::move(a));
  }

  Type type() const { return type_; }
  bool is_null() const { return type_ == Type::Null; }
  /// Typed access; throws std::invalid_argument on a type mismatch.
  bool boolean() const;
  double number() const;
  int integer() const;  ///< a number with no fractional part
  const std::string& str() const;
  const Array& items() const;
  const Object& members() const;

  const Value* find(const std::string& key) const;  ///< nullptr if absent
  const Value& at(const std::string& key) const;    ///< throws if absent
  double number(const std::string& key, double fallback) const;
  int integer(const std::string& key, int fallback) const;
  bool boolean(const std::string& key, bool fallback) const;
  std::string str(const std::string& key, const std::string& fallback) const;

  Value& set(const std::string& key, Value v);  ///< objects only
  Value& push(Value v);                         ///< arrays only

  /// Non-finite numbers are written as null.
  std::string dump() const;
  static Value parse(const std::string& text);  ///< throws on invalid JSON

 private:
  void write(std::string& out) const;
  Type type_ = Type::Null;
  bool bool_ = false;
  double num_ = 0;
  std::string str_;
  Array arr_;
  Object obj_;
};

}  // namespace qgem::api
