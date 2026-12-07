#include "keta/legacy_syntaxe.h"

#include <algorithm>
#include <cctype>
#include <sstream>

#include "keta/json.h"

namespace keta::legacy {

namespace {

#include "keta/legacy_syntaxe.inc"

std::string up(const std::string& s) {
  std::string r = s;
  for (char& c : r) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
  return r;
}

std::set<std::string> word_set(const json::Value& o, const char* key) {
  std::set<std::string> out;
  if (const json::Value* a = o.get(key))
    for (const json::Value& w : a->as_array()) out.insert(w.as_string());
  return out;
}

const std::map<std::string, CommandSyntax>& table() {
  static const std::map<std::string, CommandSyntax> t = [] {
    std::map<std::string, CommandSyntax> out;
    const json::Value doc = json::Value::parse(kLegacySyntaxeJson);
    for (const auto& [name, o] : doc.members()) {
      CommandSyntax c;
      c.name = name;
      c.block = o.at("bloc").as_bool();
      c.block_if_alone = o.get("bloc_si_seul") && o.at("bloc_si_seul").as_bool();
      const std::string h = o.at("entete").as_string();
      c.header = h == "numero_titre"         ? CommandSyntax::Header::NumberTitle
                 : h == "numero_titre_ligne" ? CommandSyntax::Header::NumberTitleLine
                 : h == "etude"              ? CommandSyntax::Header::Etude
                 : h == "resu"               ? CommandSyntax::Header::Resu
                 : h == "mots"               ? CommandSyntax::Header::Words
                                             : CommandSyntax::Header::None;
      if (const json::Value* hw = o.get("entete_mots"))
        for (const json::Value& w : hw->as_array()) c.header_words.push_back(w.as_string());
      c.list = o.at("liste").as_bool();
      c.stream = o.get("flux") && o.at("flux").as_bool();
      c.starts = word_set(o, "debuts");
      c.starts2 = word_set(o, "debuts_etage2");
      c.continues = word_set(o, "suites");
      c.continues_bare = word_set(o, "suites_liste_seule");
      c.words = word_set(o, "mots");
      if (const json::Value* s = o.get("sous"))
        for (const auto& [key, so] : s->members()) {
          SubSyntax sub;
          sub.list = so.at("liste").as_bool();
          sub.starts = word_set(so, "debuts");
          sub.follow = so.get("suite") && so.at("suite").as_bool();
          sub.prefix = so.get("prefixe") && so.at("prefixe").as_bool();
          c.subs[key] = sub;
        }
      c.message = o.at("message").as_string();
      if (const json::Value* hm = o.get("message_entete")) c.header_message = hm->as_string();
      if (const json::Value* m = o.get("messages"))
        for (const auto& [key, v] : m->members()) c.messages[key] = v.as_string();
      out[name] = c;
    }
    return out;
  }();
  return t;
}

const std::set<std::string>& dictionary() {
  static const std::set<std::string> d = [] {
    std::set<std::string> out;
    std::istringstream in(kLegacyDictionnaire);
    std::string w;
    while (in >> w) out.insert(w);
    return out;
  }();
  return d;
}

bool list_word(const std::string& kw) {
  return kw == "A" || kw == "PAS" || kw == "TOUT" || kw == "TOUTES";
}

}

bool CommandSyntax::knows(const std::string& w) const {
  if (starts.count(w) || starts2.count(w) || continues.count(w) || continues_bare.count(w) || words.count(w) ||
      list_word(w) || w == name)
    return true;
  for (const auto& [k, s] : subs)
    if (k == w || s.starts.count(w)) return true;
  return false;
}

const CommandSyntax* command_syntax(const std::string& word) {
  auto it = table().find(word);
  return it == table().end() ? nullptr : &it->second;
}

bool legacy_dictionary_word(const std::string& word) { return dictionary().count(word) > 0; }

std::string keyword_of(const Tok& t) {
  if (t.str || t.s.empty() || is_legacy_number(t.s)) return "";
  const std::string& written = t.raw.empty() ? t.s : t.raw;
  const unsigned char c0 = static_cast<unsigned char>(written[0]);
  if (!std::isalpha(c0) && written[0] != '_' && written[0] != '$') return "";
  if (!legacy_dictionary_word(written)) return "";
  return up(t.s);
}

bool starts_list(const Tok& t) {
  if (t.str) return false;
  if (is_legacy_number(t.s)) return true;
  const std::string k = keyword_of(t);
  return k == "TOUT" || k == "TOUTES";
}

namespace {

bool bare_list(const Statement& st) {
  for (const Tok& t : st) {
    if (t.str) return false;
    if (t.s == "," || is_legacy_number(t.s)) continue;
    if (!list_word(keyword_of(t))) return false;
  }
  return true;
}

}

Accept block_accepts(OpenBlock& b, const Statement& st) {
  if (st.empty() || !b.cmd) return Accept::No;
  const CommandSyntax& c = *b.cmd;
  const std::string kw = keyword_of(st[0]);
  const bool lst = starts_list(st[0]);
  if (!b.sub.empty()) {
    auto it = c.subs.find(b.sub);
    if (it != c.subs.end()) {
      if (it->second.list && lst) {
        b.after_list = true;
        b.bare_list = bare_list(st);
        return it->second.prefix ? Accept::SubList : Accept::New;
      }
      if (!kw.empty() && it->second.starts.count(kw))
        return it->second.follow ? Accept::Continue : Accept::New;
    }
  }
  if (!kw.empty() && (c.starts2.count(kw) || (c.starts.count(kw) && !b.stage2))) {
    b.sub = c.subs.count(kw) ? kw : std::string();
    b.after_list = b.bare_list = false;
    if (c.starts2.count(kw)) b.stage2 = true;
    return Accept::New;
  }
  if (c.list && lst) {
    b.sub.clear();
    b.after_list = true;
    b.bare_list = bare_list(st);
    return Accept::New;
  }
  if (b.after_list && !kw.empty() &&
      (c.continues.count(kw) || (b.bare_list && c.continues_bare.count(kw)))) {
    b.bare_list = false;
    return Accept::Continue;
  }
  return Accept::No;
}

std::size_t header_length(const CommandSyntax& c, const Statement& st) {
  std::size_t i = 1;
  switch (c.header) {
    case CommandSyntax::Header::None:
      break;
    case CommandSyntax::Header::NumberTitle:
    case CommandSyntax::Header::NumberTitleLine: {
      auto header_word = [&] {
        if (i < st.size() && std::find(c.header_words.begin(), c.header_words.end(),
                                       keyword_of(st[i])) != c.header_words.end()) {
          ++i;
          return true;
        }
        return false;
      };
      const bool before = header_word();
      if (i < st.size() && !st[i].str && is_legacy_number(st[i].s)) ++i;
      if (!before) header_word();
      if (i < st.size() && keyword_of(st[i]) == "COMB") ++i;
      if (i < st.size() && st[i].str) {
        ++i;
        while (i < st.size() && !st[i].str &&
               (is_legacy_number(st[i].s) || st[i].s == "," || keyword_of(st[i]) == "A" ||
                keyword_of(st[i]) == "PAS"))
          ++i;
      }
      break;
    }
    case CommandSyntax::Header::Etude:
      if (i < st.size() && (keyword_of(st[i]) == "SUP" || keyword_of(st[i]) == "SEUL")) ++i;
      break;
    case CommandSyntax::Header::Words:
      for (const std::string& w : c.header_words)
        if (i < st.size() && keyword_of(st[i]) == w) ++i;
      break;
    case CommandSyntax::Header::Resu:
      if (i < st.size() && keyword_of(st[i]) == "PAR") {
        ++i;
        if (i < st.size() && (keyword_of(st[i]) == "GEOM" || keyword_of(st[i]) == "CHARG")) ++i;
      }
      break;
  }
  return i;
}

std::size_t stream_end(const CommandSyntax& c, const Statement& st) {
  for (std::size_t i = 0; i < st.size(); ++i) {
    const Tok& t = st[i];
    if (t.str || t.s == "," || is_legacy_number(t.s)) continue;
    const std::string kw = keyword_of(t);
    if (kw.empty() || !c.knows(kw)) return i;
  }
  return st.size();
}

std::size_t foreign_word(const OpenBlock& b, const Statement& st) {
  const CommandSyntax& c = *b.cmd;
  if (c.words.empty()) return st.size();
  for (std::size_t i = 0; i < st.size(); ++i) {
    const Tok& t = st[i];
    if (t.str || t.s == "," || is_legacy_number(t.s)) continue;
    const std::string kw = keyword_of(t);
    if (kw.empty() || !c.knows(kw)) return i;
  }
  return st.size();
}

std::string syntax_message(const OpenBlock& b, const Statement& st) {
  const CommandSyntax& c = *b.cmd;
  const std::string kw = st.empty() ? std::string() : keyword_of(st[0]);
  auto it = c.messages.find(!b.sub.empty() ? b.sub : kw);
  return it != c.messages.end() ? it->second : c.message;
}

}
