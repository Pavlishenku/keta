#pragma once
#include <functional>
#include <map>
#include <set>
#include <string>
#include <vector>

#include "keta/core.h"

namespace keta::legacy {

struct Tok {
  std::string s;
  bool str = false;
  int line = 0;
  std::string raw{};
};
using Statement = std::vector<Tok>;

struct Env {
  std::map<std::string, double> scalars;
  std::map<std::string, std::vector<double>> lists;
  std::map<std::string, std::vector<double>> arrays;

  bool has_scalar(const std::string& lower_name) const;
  double scalar(const std::string& lower_name) const;
};

double eval_expr(const std::string& text, const Env& env);

bool is_legacy_number(const std::string& s);
double legacy_num(const std::string& s);

std::string legacy_path(const std::string& name, const std::string& base = "");

std::vector<Statement> lex(const std::string& text);

std::string dictionary_form(const std::string& word);

bool same_keyword(const std::string& word, const char* form);

std::string ecrire_number(double v, int long_entier = 9, int long_reel = 12);
bool ecrire_stops_legacy(double v);
std::vector<std::pair<int, std::string>> forbidden_characters(const std::string& text);

class Interp {
 public:
  using Sink = std::function<void(const Statement&)>;
  using Echo = std::function<void(const std::string&)>;
  using FileLoader = std::function<std::string(const std::string&)>;

  struct Where {
    std::string file;
    int line = 0;
  };

  Interp(Env& env, Sink sink);
  void set_echo(Echo e) { echo_ = std::move(e); }
  using Warn = std::function<void(const std::string&)>;
  void set_warn(Warn w) { warn_ = std::move(w); }
  using LineError = std::function<void(int, const std::string&)>;
  void set_error(LineError e) { line_error_ = std::move(e); }
  void set_file_loader(FileLoader f) { loader_ = std::move(f); }
  void set_read_filter(std::function<std::string(const std::string&)> f) { read_filter_ = std::move(f); }

  void run(const std::string& text, const std::string& file = "");
  bool scan(const std::string& text, const Sink& fn) const;

  Where where() const { return stack_.empty() ? Where{} : stack_.back(); }
  Where deck_where() const { return stack_.empty() ? Where{} : stack_.front(); }
  const std::vector<Where>& error_where() const { return error_; }

 private:
  struct Node;
  enum class Until { End, Block, One };
  std::vector<Node> parse(const std::vector<Statement>& sts, std::size_t& i,
                          Until until) const;
  enum class Flow { Normal, Break, Continue, Return };
  Flow exec(const std::vector<Node>& nodes);
  Flow exec_node(const Node& n);
  Flow run_nodes(const std::string& text, const std::string& file);
  Flow exec_stmt(const Statement& st);
  void do_assign(const std::string& lhs_raw, const Statement& rhs);
  Statement substitute(const Statement& st) const;

  Env& env_;
  Sink sink_;
  Echo echo_;
  FileLoader loader_;
  std::function<std::string(const std::string&)> read_filter_;
  int lire_depth_ = 0;
  std::vector<Where> stack_;
  std::vector<Where> error_;
  mutable int parse_line_ = 0;
  void fail_here();
  Warn warn_;
  LineError line_error_;
  std::vector<std::set<int>> overlong_;
  int long_entier_ = 9;
  int long_reel_ = 12;
  char sep_liste_ = ',';
};

}
