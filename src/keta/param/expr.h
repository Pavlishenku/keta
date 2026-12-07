#pragma once
#include <memory>
#include <stdexcept>
#include <string>

namespace keta::param::expr {

struct ParseError : std::runtime_error {
  std::size_t pos;
  ParseError(std::size_t p, const std::string& m) : std::runtime_error(m), pos(p) {}
};

struct EvalError : std::runtime_error {
  using std::runtime_error::runtime_error;
};

struct Node;

class Expr {
 public:
  static Expr parse(const std::string& source);
  double eval(const double vars[6]) const;
 private:
  std::shared_ptr<const Node> root_;
};

const char* guard_sqrt(double x);
const char* guard_pow(double a, double b);
const char* guard_div(double divisor);
const char* guard_mod(double divisor);
double finite_or_throw(double x, const std::string& op);

}
