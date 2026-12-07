#pragma once
#include <map>
#include <set>
#include <string>

#include "keta/legacy_lang.h"

namespace keta::legacy {

struct SubSyntax {
  bool list = false;
  std::set<std::string> starts;
  bool follow = false;
  bool prefix = false;
};

struct CommandSyntax {
  enum class Header { None, NumberTitle, NumberTitleLine, Etude, Resu, Words };
  std::string name;
  bool block = false;
  bool block_if_alone = false;
  Header header = Header::None;
  bool list = false;
  bool stream = false;
  std::set<std::string> starts, starts2, continues, continues_bare, words;
  std::vector<std::string> header_words;
  std::map<std::string, SubSyntax> subs;
  std::string message;
  std::string header_message;
  std::map<std::string, std::string> messages;
  bool knows(const std::string& word) const;
};

const CommandSyntax* command_syntax(const std::string& word);

bool legacy_dictionary_word(const std::string& word);

std::string keyword_of(const Tok& t);

bool starts_list(const Tok& t);

struct OpenBlock {
  const CommandSyntax* cmd = nullptr;
  std::string sub;
  bool after_list = false;
  bool bare_list = false;
  bool stage2 = false;
};

enum class Accept {
  No,
  New,
  SubList,
  Continue,
};
Accept block_accepts(OpenBlock& b, const Statement& st);

std::size_t header_length(const CommandSyntax& c, const Statement& st);

std::size_t stream_end(const CommandSyntax& c, const Statement& st);

std::size_t foreign_word(const OpenBlock& b, const Statement& st);

std::string syntax_message(const OpenBlock& b, const Statement& st);

}
