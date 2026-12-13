#include "keta/legacy_lang.h"

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <cstdlib>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <set>
#include <sstream>

#include "keta/legacy_syntaxe.h"

namespace keta::legacy {
namespace {

std::string lower(std::string s) {
  for (char& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
  return s;
}
std::string upper(std::string s) {
  for (char& c : s) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
  return s;
}

bool legacy_ident_start(char c) {
  return std::isalpha(static_cast<unsigned char>(c)) || c == '_' || c == '$' || c == '@' ||
         c == '{' || c == '|' || c == '}';
}
bool legacy_ident_char(char c) { return legacy_ident_start(c) || std::isdigit(static_cast<unsigned char>(c)); }
std::string fmt_num(double v) {
  char buf[40];
  std::snprintf(buf, sizeof buf, "%.17g", v);
  return buf;
}

const std::set<std::string>& keyword_blacklist() {
  static const std::set<std::string> k = {
      "a",    "pas",  "de",   "or",   "ex",   "mi",  "x",   "y",    "z",    "e",
      "nu",   "ro",   "sx",   "sy",   "sz",   "ix",  "iy",  "iz",   "vy",   "vz",
      "wy",   "wz",   "n",    "ty",   "tz",   "mx",  "my",  "mz",   "dx",   "dy",
      "dz",   "rx",   "ry",   "rz",   "fx",   "fy",  "fz",  "tout", "toutes",
      "uni",  "lin",  "con",  "glo",  "loc",  "pro", "rel", "abs",  "el",   "di",
      "id",   "se",   "sup",  "inf",  "pos",  "neg", "cte", "var",  "si",   "pour",
      "sinon", "et",  "ou",   "non",  "vide", "dim", "get", "fin",  "max",  "min"};
  return k;
}

const std::string* dictionary_target(const std::string& upper_word) {
  static const std::map<std::string, std::string> forms = {
      {"ABSC", "XS"}, {"ABSCISSE", "XS"}, {"ABSOLU", "ABS"}, {"ACTIV", "ACTIVATION"},
      {"ACTIVATE", "ACTIVER"}, {"ADIABATIC", "ADIABATIQUE"}, {"ADVANCE", "AVANCE"},
      {"AGGREGATE", "GRANULAT"}, {"AGGREGATE_CONTENT", "QUANTITE_AGREGAT"},
      {"AJUST", "AJUSTEMENT"}, {"ALIGN", "ALIGNE"}, {"ALL", "TOUT"}, {"ANALYSIS", "ANALYSE"},
      {"AND", "ET"}, {"APPUIS", "APPUI"}, {"ARMA", "ARMATURE"}, {"ARTICULATION", "ART"},
      {"AUTO", "AUTOMATIQUE"}, {"AXLE", "ESSIEU"}, {"AXLES", "ESSIEU"}, {"BAR", "BARRE"},
      {"BARRES", "BARRE"}, {"BARS", "BARRE"}, {"BILIN", "BILINEAIRE"}, {"BRAKE", "FREIN"},
      {"BUCKLING", "FLAMBEMENT"}, {"BURNING", "INCENDIE"}, {"CABLES", "CABLE"},
      {"CARACTERISTIQUE", "CARA"}, {"CEMENT_CONTENT", "QUANTITE_CIMENT"}, {"CENTRER", "CENTR"},
      {"CHANTIER_23M3", "CH_23M3"}, {"CHANTIER_34M3", "CH_34M3"}, {"CHARGE", "CHARG"}, {"CHARGES", "CHARG"},
      {"CHE", "IMPACT"}, {"CHENILLE", "IMPACT"}, {"CLASS", "CLASSE"}, {"COATING", "ENROBAGE"},
      {"COEFF", "COEF"}, {"COMBINAISON", "COMB"}, {"COMBINAISONS", "COMB"},
      {"COMBINATION", "COMB"}, {"COMBINATIONS", "COMB"}, {"CONC", "CON"}, {"CONCENTRE", "CON"},
      {"CONDUCTIVITY", "CONDUCTIVITE"}, {"CONSTANT", "CONS"}, {"CONSTANTE", "CONS"},
      {"CONSTANTES", "CONS"}, {"CONTOUR", "PERIMETRE"}, {"CONTRAINTE", "CONTR"},
      {"CONTRAINTES", "CONTR"}, {"CONV", "CONVOI"}, {"CONVOY", "CONVOI"},
      {"CORRELATED", "CORRELE"}, {"CREEP", "FLUAGE"}, {"CURING_TIME", "TEMPS_CURE"},
      {"DAMPING", "AMORTISSEMENT"}, {"DEACTIVATE", "DESACTIVER"}, {"DECK", "TABLIER"},
      {"DEFORMATION", "DEFOR"}, {"DEFORMATIONS", "DEFOR"}, {"DEFORMEE", "DEFOR"},
      {"DENSITE", "DENS"}, {"DENSITY", "DENS"}, {"DEPLACEMENT", "DEPLA"},
      {"DEPLACEMENTS", "DEPLA"}, {"DESSIN", "DESS"}, {"DIA", "DIAMETRE"},
      {"DIAMETER", "DIAMETRE"}, {"DIRECTION", "DIR"}, {"DISPLA", "DEPLA"},
      {"DISPLACEMENTS", "DEPLA"}, {"DURATION", "DUREE"}, {"DYNAMIC", "DYNAMIQUE"},
      {"EC", "ECRIRE"}, {"EC2_2010", "EC2"}, {"ECCENTRICITY", "EXC"}, {"EFF", "EFFORT"},
      {"EFFACER", "CLS"}, {"EFFORTS", "EFFORT"}, {"EIGEN", "PROPRE"},
      {"EMISSIVITY", "EMISSIVITE"}, {"END", "FIN"}, {"ENERGY", "ENERGIE"},
      {"ENR", "ENREGISTRER"}, {"ENREGIS", "ENREGISTRER"}, {"ENVELOPE", "ENV"},
      {"ENVELOPES", "ENV"}, {"ENVELOPPE", "ENV"}, {"ENVELOPPES", "ENV"}, {"ESS", "ESSIEU"},
      {"ESSIEUX", "ESSIEU"}, {"EXCENTREMENT", "EXC"}, {"EXIT", "QUITTER"}, {"EXT", "EXTERIEUR"},
      {"EXTR", "GET"}, {"EXTRAIRE", "GET"}, {"FICH", "FICHIER"}, {"FILE", "FICHIER"},
      {"FIRE", "FEU"}, {"FLAMB", "FLAMBEMENT"}, {"FOR", "POUR"}, {"FPRG", "FPK"},
      {"FREE", "LIBRE"}, {"FREINAGE", "FREIN"}, {"FREQUENCY", "FREQUENCE"}, {"FREQUENT", "FREQ"},
      {"FROM", "DE"}, {"GAS_LAW", "LOI_GAZ"}, {"GENERATE", "GENER"}, {"GENERER", "GENER"},
      {"GEOMETRIE", "GEOM"}, {"GEOMETRY", "GEOM"}, {"GISE", "GIS"}, {"GISEMENT", "GIS"},
      {"GLOBAL", "GLO"}, {"HISTO", "HISTORIQUE"}, {"HISTORY", "HISTORIQUE"}, {"HOT", "CHAUD"},
      {"IF", "SI"}, {"IFNOT", "SINON"}, {"INCEN", "INCENDIE"}, {"INJECT", "INJECTER"},
      {"INSIDE", "INTERIEUR"}, {"ISO840", "CN"}, {"JACK", "VERINER"}, {"KBARRES", "KBARRE"},
      {"KEEP", "GARDER"}, {"K_CREEP_AUTO", "K_FLUAGE_ENDOGENE"},
      {"K_CREEP_AUTO_KINETIC", "K_FLUAGE_ENDOGENE_CINETIQUE"},
      {"K_CREEP_DESIC_KINETIC", "K_FLUAGE_DESSIC_CINETIQUE"},
      {"K_CREEP_DESSICATION", "K_FLUAGE_DESSICATION"}, {"K_CREEP_ENDOGENE", "K_FLUAGE_ENDOGENE"},
      {"K_CREEP_KINETIC", "K_FLUAGE_CINETIQUE"}, {"K_SHAPE", "K_FORME"},
      {"K_SHRINKAGE_AUTO", "K_RETRAIT_ENDOGENE"},
      {"K_SHRINKAGE_AUTO_KINETIC", "K_RETRAIT_ENDOGENE_CINETIQUE"},
      {"K_SHRINKAGE_DESIC_KINETIC", "K_RETRAIT_DESSIC_CINETIQUE"},
      {"K_SHRINKAGE_DESSICATION", "K_RETRAIT_DESSICATION"},
      {"K_SHRINKAGE_ENDOGENE", "K_RETRAIT_ENDOGENE"}, {"LAMINATED", "LAMINE"}, {"LANE", "VOIE"},
      {"LENGTH", "LONG"}, {"LIMESTONE", "CALCAIRE"}, {"LIST", "LISTER"}, {"LIVE_LOAD", "SURCH"},
      {"LIVE_LOADS", "SURCH"}, {"LOAD", "CHARG"}, {"LOADS", "CHARG"}, {"LONGUEUR", "LONG"},
      {"LOSS", "PERTE"}, {"MASS", "MASSE"},
      {"MASSIC_SPECIFIC_HEAT", "CHALEUR_SPECIFIQUE_MASSIQUE"}, {"MATERIAU", "MAT"},
      {"MAXCAM", "MAX_CAM"}, {"MAXFILE", "MAX_FILE"}, {"MAXTRUCK", "MAX_CAM"},
      {"MAX_LANE", "MAX_FILE"}, {"MAX_TRUCK", "MAX_CAM"}, {"MESH", "MAILLE"},
      {"METHOD", "METHODE"}, {"MODIF", "MODIFIER"}, {"MODIFY", "MODIFIER"},
      {"MONOCHR", "MONOCHROME"}, {"NEWTONRAPHSON", "NEWTON_RAPHSON"}, {"NODE", "NOEUD"},
      {"NODES", "NOEUD"}, {"NOEUDS", "NOEUD"}, {"NOT", "NON"}, {"NUMBER", "NOMBRE"},
      {"ONLY", "SEUL"}, {"OR_ELSE", "OU"}, {"OUTPUT", "SORTIE"}, {"OUTSIDE", "EXTERIEUR"},
      {"PA", "PAS"}, {"PAGINE", "PAGINATION"}, {"PARABOLE", "PARABOL"}, {"PASCONV", "PAS_CONV"},
      {"PASLIGNE", "PAS_LIGNE"}, {"PEDESTRIAN", "PIETON"}, {"PERIMETER", "PERIMETRE"},
      {"PERIOD", "PERIODE"}, {"PERIODES", "PERIODE"}, {"PERIODS", "PERIODE"},
      {"PERTES", "PERTE"}, {"PHAS", "PHASAGE"}, {"PLASTIC", "PLASTIQUE"},
      {"PONDERATION", "POND"}, {"POND_VS", "PONDVS"}, {"PRECONTRAINTE", "PREC"},
      {"PRESTRESS", "PREC"}, {"PROJECT", "PRO"}, {"PROP", "CARA"}, {"PROPERTIES", "CARA"},
      {"PROPRIETES", "CARA"}, {"QUIT", "QUITTER"}, {"RAY", "RAYON"}, {"REACTION", "REAC"},
      {"READ", "LIRE"}, {"RECORD", "ENREGISTRER"}, {"REDUCE", "REDUIT"},
      {"REINFORCEMENT", "ARMATURE"}, {"RELAT", "REL"}, {"RELATIF", "REL"},
      {"RELEASE_BENCH", "RELACHER_BANC"}, {"RESPONSE", "REPONSE"}, {"RESTRAINT", "APPUI"},
      {"RESTRAINTS", "APPUI"}, {"RESULTATS", "RESU"}, {"RET", "RETOUR"}, {"RETURN", "RETOUR"},
      {"RG", "FPK"}, {"RHO_FIRE", "RHO_FEU"}, {"ROTATION", "ROT"}, {"ROUE", "YL"},
      {"ROUES", "YL"}, {"RO_FEU", "RHO_FEU"}, {"SAUVER", "SAUV"}, {"SELECT", "SELEC"},
      {"SELECTER", "SELEC"}, {"SELF", "PROPRE"}, {"SHRINKAGE", "RETRAIT"}, {"SIDEWALK", "TROT"},
      {"SILI", "SILICE"}, {"SILICA", "SILICE"}, {"SLAB", "DALLE"}, {"SLOPE", "PENTE"},
      {"SPATIAL", "SPATIALE"}, {"SPECIALE", "SPECIAL"}, {"SPECT", "SPECTRE"},
      {"SPECTRUM", "SPECTRE"}, {"SPEED", "VITESSE"}, {"STATE", "ETAT"}, {"STEEL", "ACIER"},
      {"STEP", "PAS"}, {"STEP_CABLE", "PAS_CABLE"}, {"STIFFNESS", "RIGIDITE"},
      {"STRESS", "CONTR"}, {"STRESSG", "CONTRG"}, {"STUDY", "ETUDE"}, {"SURCHARGE", "SURCH"},
      {"SURCHARGES", "SURCH"}, {"TAUX", "RATIO"}, {"TEMPERATURE", "TEMP"},
      {"TENSION_BENCH", "TENDRE_BANC"}, {"TETA", "THETA"}, {"THICKNESS", "EPAISSEUR"},
      {"THRESHOLD", "SEUIL"}, {"TIME", "TEMPS"}, {"TIME_STEP", "PAS_TEMPS"}, {"TITLE", "TITRE"},
      {"TO", "A"}, {"TOUS", "TOUT"}, {"TOUTE", "TOUT"}, {"TRACEUR", "TRA"}, {"TROTTOIR", "TROT"},
      {"T_THERMIQUE", "T_THERM"}, {"UNIFORME", "UNI"}, {"VOIES", "VOIE"}, {"VZVY", "VYVZ"},
      {"VZWY", "WYVZ"}, {"WALL_LAW", "LOI_PAROI"}, {"WATER_CONTENT", "QUANTITE_EAU"},
      {"WEIGHT", "POIDS"}, {"WIDTH", "LARG"}, {"WRITE", "ECRIRE"}, {"WZVY", "VYWZ"},
      {"WZWY", "WYWZ"}, {"YES", "OUI"}, {"ZONES", "ZONE"}, {"ZONETRANS", "ZONE_TRANS"}};
  auto it = forms.find(upper_word);
  return it == forms.end() ? nullptr : &it->second;
}

}

bool same_keyword(const std::string& word, const char* form) {
  static const std::map<std::string, int> family = {
      {"LIN", 1}, {"LINEAIRE", 1}, {"PARA", 2}, {"PARABOL", 2}, {"PARABOLE", 2},
      {"LOC", 3}, {"LOCAL", 3},    {"SE", 4},   {"SEC", 4},     {"SECTION", 4}};
  const std::string w = upper(word);
  if (w == form) return true;
  auto a = family.find(w), b = family.find(form);
  return a != family.end() && b != family.end() && a->second == b->second;
}

namespace {
std::string legacy_real_field(double v, int w) {
  if (w < 1) return std::string();
  std::string s(static_cast<std::size_t>(w), ' ');
  if (v < 0) s[0] = '-';
  const double bias = std::fabs(v * 1e-10) <= 1e-10 ? std::fabs(v * 1e-10) : 1e-10;
  double a = bias + std::fabs(v);
  const int e = a != 0.0 ? static_cast<int>(std::log10(a)) : 0;
  const double point_one = static_cast<double>(0.1f);
  int last;
  int point;
  double x;
  if (w < e + 3) {
    if (e > 99 || w < 7) return std::string(static_cast<std::size_t>(w), '*');
    x = a * std::pow(10.0, w - 7) * std::pow(10.0, -e);
    s[static_cast<std::size_t>(w - 4)] = 'E';
    s[static_cast<std::size_t>(w - 3)] = '+';
    s[static_cast<std::size_t>(w - 2)] = static_cast<char>('0' + e / 10);
    s[static_cast<std::size_t>(w - 1)] = static_cast<char>('0' + e % 10);
    last = w - 4;
    point = 3;
  } else {
    const int ie = std::max(e, 0);
    point = ie + 3;
    last = w;
    x = std::pow(10.0, w - ie - 3) * a;
  }
  x += point_one;
  auto digit = [](double d) {
    const int k = static_cast<int>(d);
    return static_cast<char>('0' + std::clamp(k, 0, 9));
  };
  for (int k = last; k > point; --k) {
    s[static_cast<std::size_t>(k - 1)] = digit(std::fmod(x, 10.0));
    x *= 0.1;
  }
  s[static_cast<std::size_t>(point - 1)] = '.';
  for (int k = point - 1; k >= 2; --k) {
    s[static_cast<std::size_t>(k - 1)] =
        digit(k == point - 1 ? std::fmod(x, 10.0) : x - std::trunc(x / 10.0) * 10.0);
    x *= 0.1;
  }
  if (x >= 1.0) s[0] = digit(x);
  return s;
}
}

std::string ecrire_number(double v, int long_entier, int long_reel) {
  long long iv;
  if (std::fabs(v) > 1e7) iv = v >= 0 ? 10000000 : -10000000;
  else iv = static_cast<long long>(std::trunc(v));
  const bool real = std::pow(10.0, long_entier) <= v || v - static_cast<double>(iv) != 0.0;
  if (!real) return std::to_string(iv);
  return legacy_real_field(v, long_reel);
}

std::vector<std::pair<int, std::string>> forbidden_characters(const std::string& text) {
  std::vector<std::pair<int, std::string>> out;
  std::stringstream ss(text);
  std::string l;
  int n = 0;
  while (std::getline(ss, l)) {
    ++n;
    std::string code;
    char q = 0;
    for (char c : l) {
      if (q) {
        if (c == q) q = 0;
        continue;
      }
      if (c == '\'' || c == '"') {
        q = c;
        continue;
      }
      if (c == '#') break;
      code += c;
    }
    std::size_t b = code.find_first_not_of(" \t");
    std::string head;
    for (std::size_t k = b; k != std::string::npos && k < code.size() && legacy_ident_char(code[k]); ++k)
      head += static_cast<char>(std::toupper(static_cast<unsigned char>(code[k])));
    const bool ecrire = head == "ECRIRE" || head == "EC" || head == "WRITE";
    std::string hits;
    for (char c : code) {
      const unsigned char u = static_cast<unsigned char>(c);
      const bool bad = u >= 127 || std::strchr("!:?[\\]`~^", c) != nullptr ||
                       (!ecrire && (c == '%' || c == '&'));
      if (bad && c != '\0' && hits.find(c) == std::string::npos) hits += c;
    }
    if (!hits.empty()) out.emplace_back(n, hits);
  }
  return out;
}

struct LineCut {
  int line = 0;
  bool inside = false;
  std::size_t length = 0;
};

constexpr std::size_t kLegacyLineLength = 255;

std::vector<LineCut> line_cuts(std::string& text) {
  std::vector<LineCut> out;
  std::size_t a = 0;
  for (int line = 1; a <= text.size(); ++line) {
    std::size_t b = text.find('\n', a);
    if (b == std::string::npos) b = text.size();
    std::size_t e = b;
    while (e > a && std::isspace(static_cast<unsigned char>(text[e - 1]))) --e;
    if (e - a > kLegacyLineLength) {
      char q = 0;
      std::size_t open = 0;
      bool comment = false;
      for (std::size_t k = a; k < a + kLegacyLineLength && !comment; ++k) {
        const char c = text[k];
        if (q) q = c == q ? 0 : q;
        else if (c == '\'' || c == '"') q = c, open = k;
        else comment = c == '#';
      }
      if (!comment) {
        auto joins = [](char c) { return !std::isspace(static_cast<unsigned char>(c)) && c != ';'; };
        const std::size_t at = a + kLegacyLineLength;
        const bool inside = q != 0 || (joins(text[at - 1]) && joins(text[at]));
        std::size_t keep = at;
        if (q) keep = open;
        else if (inside)
          while (keep > a && joins(text[keep - 1])) --keep;
        out.push_back({line, inside, e - a});
        text.erase(keep, b - keep);
        b = keep;
      }
    }
    a = b + 1;
  }
  return out;
}

std::vector<Statement> split_header_loops(std::vector<Statement> sts) {
  std::vector<Statement> out;
  out.reserve(sts.size());
  for (Statement& st : sts) {
    std::size_t k = 1;
    while (k < st.size() && (st[k].str || upper(st[k].s) != "POUR")) ++k;
    if (k < st.size()) {
      const Statement head(st.begin(), st.begin() + static_cast<long>(k));
      static const CommandSyntax kPhasage = [] {
        CommandSyntax p;
        p.name = "PHASAGE";
        p.block = true;
        p.header = CommandSyntax::Header::NumberTitle;
        return p;
      }();
      const std::string w = keyword_of(st[0]);
      const CommandSyntax* c = w == "PHASAGE" ? &kPhasage : command_syntax(w);
      if (c && c->block && header_length(*c, head) == k) {
        out.push_back(head);
        out.emplace_back(st.begin() + static_cast<long>(k), st.end());
        continue;
      }
    }
    out.push_back(std::move(st));
  }
  return out;
}

bool ecrire_stops_legacy(double v) {
  return !(v < 2147483648.0 && v >= -2147483648.0);
}

std::string dictionary_form(const std::string& word) {
  std::size_t n = 0;
  while (n < word.size() && (std::isalnum(static_cast<unsigned char>(word[n])) || word[n] == '_'))
    ++n;
  if (n == 0 || std::isdigit(static_cast<unsigned char>(word[0])) ||
      (n < word.size() && word[n] != '('))
    return word;
  const std::string* target = dictionary_target(upper(word.substr(0, n)));
  return target ? *target + word.substr(n) : word;
}

bool Env::has_scalar(const std::string& n) const { return scalars.count(n) > 0; }
double Env::scalar(const std::string& n) const {
  auto it = scalars.find(n);
  require(it != scalars.end(), "variable inconnue '" + n + "'");
  return it->second;
}

bool is_legacy_number(const std::string& s) {
  if (s.empty()) return false;
  std::size_t i = (s[0] == '+' || s[0] == '-') ? 1 : 0;
  bool digits = false, dot = false, exp = false, exp_digits = false;
  for (; i < s.size(); ++i) {
    char c = s[i];
    if (std::isdigit(static_cast<unsigned char>(c))) {
      (exp ? exp_digits : digits) = true;
    } else if (c == '.' && !dot && !exp) {
      dot = true;
    } else if ((c == 'e' || c == 'E' || c == 'd' || c == 'D') && digits && !exp) {
      exp = true;
      if (i + 1 < s.size() && (s[i + 1] == '+' || s[i + 1] == '-')) ++i;
    } else {
      return false;
    }
  }
  return digits && (!exp || exp_digits);
}

double legacy_num(const std::string& s) {
  std::string t = s;
  for (char& c : t)
    if (c == 'd' || c == 'D') c = 'e';
  errno = 0;
  char* end = nullptr;
  const double v = std::strtod(t.c_str(), &end);
  require(end != t.c_str(), "nombre '" + s + "' illisible");
  require(errno != ERANGE,
          "nombre '" + s + "' hors de l'etendue des reels (de 2.2E-308 a 1.8E+308 en valeur absolue)");
  return v;
}

std::string legacy_path(const std::string& name, const std::string& base) {
  namespace fs = std::filesystem;
  std::string n = name;
  for (char& c : n)
    if (c == '\\') c = '/';
  const fs::path rel(n);
  const fs::path root = rel.is_absolute() || base.empty() ? fs::path() : fs::path(base);
  std::error_code ec;
  if (fs::exists(root / rel, ec)) return (root / rel).string();
  auto low = [](std::string x) {
    for (char& c : x) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return x;
  };
  fs::path cur = rel.is_absolute() ? rel.root_path() : root;
  const fs::path parts = rel.relative_path();
  std::size_t left = static_cast<std::size_t>(std::distance(parts.begin(), parts.end()));
  for (const fs::path& part : parts) {
    --left;
    const fs::path exact = cur / part;
    if (fs::exists(exact, ec)) {
      cur = exact;
      continue;
    }
    bool found = false;
    const fs::path dir = cur.empty() ? fs::path(".") : cur;
    if (fs::is_directory(dir, ec))
      for (const fs::directory_entry& e : fs::directory_iterator(dir, ec))
        if (low(e.path().filename().string()) == low(part.string())) {
          cur = cur / e.path().filename();
          found = true;
          break;
        }
    if (!found) return left == 0 ? (cur / part).string() : (root / rel).string();
  }
  return cur.string();
}

std::vector<Statement> lex(const std::string& text) {
  std::vector<std::string> phys;
  {
    std::stringstream ss(text);
    std::string line;
    while (std::getline(ss, line)) {
      if (!line.empty() && line.back() == '\r') line.pop_back();
      phys.push_back(line);
    }
  }
  auto strip_comment = [](const std::string& l) {
    std::string out;
    char q = 0;
    for (std::size_t i = 0; i < l.size(); ++i) {
      char c = l[i];
      if (c == '\'' || c == '"') {
        if (!q) q = c;
        else if (q == c) q = 0;
      }
      if (c == '#' && !q) break;
      require(!(c == '#' && q),
              "'#' dans une chaine de caracteres : l'original y voit un commentaire, la chaine "
              "reste ouverte et l'original s'arrete sans calcul");
      out += c;
    }
    return out;
  };
  std::vector<std::string> logical;
  std::vector<int> logical_line;
  std::string pending;
  int pending_line = 0;
  for (std::size_t k = 0; k < phys.size(); ++k) {
    std::string l = strip_comment(phys[k]);
    std::size_t end = l.find_last_not_of(" \t");
    bool cont = end != std::string::npos && l[end] == ',';
    if (pending.empty()) pending_line = static_cast<int>(k) + 1;
    pending += l;
    if (cont) {
      pending += ' ';
      continue;
    }
    logical.push_back(pending);
    logical_line.push_back(pending_line);
    pending.clear();
  }
  if (!pending.empty()) {
    logical.push_back(pending);
    logical_line.push_back(pending_line);
  }

  std::vector<Statement> out;
  for (std::size_t li = 0; li < logical.size(); ++li) {
    const std::string& line = logical[li];
    const int line_no = logical_line[li];
    Statement cur;
    auto push = [&](Statement st) {
      for (Tok& t : st) {
        t.line = line_no;
        if (t.str) continue;
        std::string form = dictionary_form(t.s);
        if (form != t.s) {
          t.raw = std::move(t.s);
          t.s = std::move(form);
        }
      }
      out.push_back(std::move(st));
    };
    auto flush = [&]() {
      if (!cur.empty()) push(cur);
      cur.clear();
    };
    std::size_t i = 0;
    while (i < line.size()) {
      char c = line[i];
      if (c == ' ' || c == '\t') {
        ++i;
        continue;
      }
      if (c == ';') {
        flush();
        ++i;
        continue;
      }
      if (c == '\'' || c == '"') {
        const char q = c;
        std::string s;
        ++i;
        while (i < line.size()) {
          if (line[i] == q && i + 1 < line.size() && line[i + 1] == q) {
            s += q;
            i += 2;
          } else if (line[i] == q) {
            ++i;
            break;
          } else {
            s += line[i++];
          }
        }
        cur.push_back({s, true});
        continue;
      }
      if (c == '<' && i + 1 < line.size() && line[i + 1] == '<') {
        flush();
        push({{"<<", false}});
        i += 2;
        continue;
      }
      if (c == '>' && i + 1 < line.size() && line[i + 1] == '>') {
        flush();
        push({{">>", false}});
        i += 2;
        continue;
      }
      if (c == ',') {
        cur.push_back({",", false});
        ++i;
        continue;
      }
      std::string s;
      while (i < line.size()) {
        char d = line[i];
        if (d == ' ' || d == '\t' || d == ';' || d == ',' || d == '\'' || d == '"') break;
        if ((d == '<' && i + 1 < line.size() && line[i + 1] == '<') ||
            (d == '>' && i + 1 < line.size() && line[i + 1] == '>'))
          break;
        s += d;
        ++i;
      }
      cur.push_back({s, false});
    }
    flush();
  }
  return out;
}

namespace expr {

struct Lexer {
  const std::string& s;
  const Env& env;
  std::size_t i = 0;
  void skip() {
    while (i < s.size() && (s[i] == ' ' || s[i] == '\t')) ++i;
  }
  bool eat(const char* op) {
    skip();
    std::size_t n = std::strlen(op);
    if (s.compare(i, n, op) == 0) {
      i += n;
      return true;
    }
    return false;
  }
  bool peek_char(char c) {
    skip();
    return i < s.size() && s[i] == c;
  }
  bool done() {
    skip();
    return i >= s.size();
  }
};

double parse_ou(Lexer& lx);

void refuse_fortran_operator(Lexer& lx) {
  lx.skip();
  static const char* const kOps[] = {".EQ.", ".NE.", ".LT.", ".LE.", ".GT.", ".GE.",
                                     ".AND.", ".OR.", ".NOT."};
  static const char* const kLegacy[] = {"==", "NON(a==b)", "<", "<=", ">", ">=", "ET", "OU", "NON"};
  for (std::size_t k = 0; k < 9; ++k) {
    const std::size_t n = std::strlen(kOps[k]);
    if (lx.i + n > lx.s.size()) continue;
    std::string w = lx.s.substr(lx.i, n);
    for (char& c : w) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    if (w == kOps[k])
      fail("operateur '" + lx.s.substr(lx.i, n) + "' inconnu du langage dans '" + lx.s +
           "' : ecrire " + kLegacy[k] + " (l'original evalue ce test a faux sans message)");
  }
}

void expect_close(Lexer& lx) {
  if (lx.eat(")")) return;
  refuse_fortran_operator(lx);
  fail("parenthese fermante manquante dans '" + lx.s + "'");
}

double call_fn(const std::string& name, double x) {
  if (name == "abs") return std::fabs(x);
  if (name == "int") return std::trunc(x);
  if (name == "sqrt") {
    require(x >= 0, "sqrt d'un negatif");
    return std::sqrt(x);
  }
  if (name == "sin") return std::sin(x);
  if (name == "cos") return std::cos(x);
  if (name == "tan") return std::tan(x);
  if (name == "asin") return std::asin(x);
  if (name == "acos") return std::acos(x);
  if (name == "atan") return std::atan(x);
  if (name == "exp") return std::exp(x);
  if (name == "log") {
    require(x > 0, "log d'un non-positif");
    return std::log(x);
  }
  if (name == "sinh") return std::sinh(x);
  if (name == "cosh") return std::cosh(x);
  if (name == "tanh") return std::tanh(x);
  fail("fonction inconnue '" + name + "'");
}

bool is_fn(const std::string& name) {
  static const std::set<std::string> f = {"abs",  "int",  "sqrt", "sin",  "cos",
                                          "tan",  "asin", "acos", "atan", "exp",
                                          "log",  "sinh", "cosh", "tanh"};
  return f.count(name) > 0;
}

double parse_primary(Lexer& lx) {
  lx.skip();
  require(lx.i < lx.s.size(), "expression tronquee '" + lx.s + "'");
  char c = lx.s[lx.i];
  if (c == '(') {
    ++lx.i;
    double v = parse_ou(lx);
    expect_close(lx);
    return v;
  }
  if (std::isdigit(static_cast<unsigned char>(c)) || c == '.') {
    std::size_t j = lx.i;
    bool exp = false;
    while (j < lx.s.size()) {
      char d = lx.s[j];
      if (std::isdigit(static_cast<unsigned char>(d)) || d == '.') {
        ++j;
      } else if ((d == 'e' || d == 'E' || d == 'd' || d == 'D') && !exp &&
                 j + 1 < lx.s.size() &&
                 (std::isdigit(static_cast<unsigned char>(lx.s[j + 1])) ||
                  lx.s[j + 1] == '+' || lx.s[j + 1] == '-')) {
        exp = true;
        j += (lx.s[j + 1] == '+' || lx.s[j + 1] == '-') ? 2 : 1;
      } else {
        break;
      }
    }
    std::string num = lx.s.substr(lx.i, j - lx.i);
    lx.i = j;
    require(is_legacy_number(num), "nombre invalide '" + num + "'");
    return legacy_num(num);
  }
  if (legacy_ident_start(c)) {
    std::size_t j = lx.i;
    while (j < lx.s.size() && legacy_ident_char(lx.s[j])) ++j;
    std::string name = lower(lx.s.substr(lx.i, j - lx.i));
    lx.i = j;
    if (name == "pi") return std::acos(-1.0);
    if (name == "non") return parse_primary(lx) != 0.0 ? 0.0 : 1.0;
    if (lx.peek_char('(')) {
      ++lx.i;
      double arg = parse_ou(lx);
      expect_close(lx);
      if (is_fn(name)) return call_fn(name, arg);
      auto it = lx.env.arrays.find(name);
      require(it != lx.env.arrays.end(), "tableau ou fonction inconnu '" + name + "'");
      long idx = std::lround(arg);
      require(idx >= 1 && idx <= static_cast<long>(it->second.size()),
              "indice hors bornes pour '" + name + "'");
      return it->second[static_cast<std::size_t>(idx - 1)];
    }
    if (lx.env.has_scalar(name)) return lx.env.scalar(name);
    auto lt = lx.env.lists.find(name);
    if (lt != lx.env.lists.end() && lt->second.size() == 1) return lt->second[0];
    fail("variable inconnue '" + name + "' dans '" + lx.s + "'");
  }
  require(c != '-' && c != '+',
          "valeur ou expression numerique non interpretable '" + lx.s +
              "' (un signe suit un operateur : ecrire 2*(-3))");
  fail("expression invalide '" + lx.s + "'");
}

double parse_pow(Lexer& lx) {
  double base = parse_primary(lx);
  if (lx.eat("**")) {
    double e = parse_pow(lx);
    return std::pow(base, e);
  }
  return base;
}

double parse_mul(Lexer& lx) {
  double v = parse_pow(lx);
  for (;;) {
    lx.skip();
    if (lx.peek_char('/') && !(lx.i + 1 < lx.s.size() && lx.s[lx.i + 1] == '=')) {
      ++lx.i;
      double d = parse_pow(lx);
      require(d != 0.0, "division par zero dans '" + lx.s + "'");
      v /= d;
    } else if (lx.peek_char('*') && !(lx.i + 1 < lx.s.size() && lx.s[lx.i + 1] == '*')) {
      ++lx.i;
      v *= parse_pow(lx);
    } else {
      return v;
    }
  }
}

double parse_add(Lexer& lx) {
  lx.skip();
  double sign = 1.0;
  if (lx.peek_char('-') || lx.peek_char('+')) {
    sign = lx.s[lx.i] == '-' ? -1.0 : 1.0;
    ++lx.i;
    lx.skip();
    require(lx.i < lx.s.size() && lx.s[lx.i] != '-' && lx.s[lx.i] != '+',
            "valeur ou expression numerique non interpretable '" + lx.s + "'");
  }
  double v = sign * parse_mul(lx);
  for (;;) {
    lx.skip();
    if (lx.peek_char('+')) {
      ++lx.i;
      v += parse_mul(lx);
    } else if (lx.peek_char('-')) {
      ++lx.i;
      v -= parse_mul(lx);
    } else {
      return v;
    }
  }
}

double parse_cmp(Lexer& lx) {
  double v = parse_add(lx);
  lx.skip();
  if (lx.eat("==") || (lx.peek_char('=') && (++lx.i, true)))
    return v == parse_add(lx) ? 1.0 : 0.0;
  if (lx.eat("/=")) return v != parse_add(lx) ? 1.0 : 0.0;
  if (lx.eat("<>")) {
    parse_add(lx);
    return 0.0;
  }
  if (lx.eat(">=")) return v >= parse_add(lx) ? 1.0 : 0.0;
  if (lx.eat("<=")) return v <= parse_add(lx) ? 1.0 : 0.0;
  if (lx.eat(">")) return v > parse_add(lx) ? 1.0 : 0.0;
  if (lx.eat("<")) return v < parse_add(lx) ? 1.0 : 0.0;
  return v;
}

bool eat_word(Lexer& lx, const char* w) {
  lx.skip();
  std::size_t n = std::strlen(w), i = lx.i;
  if (i + n > lx.s.size()) return false;
  for (std::size_t k = 0; k < n; ++k)
    if (std::tolower(static_cast<unsigned char>(lx.s[i + k])) != w[k]) return false;
  if (i + n < lx.s.size() && legacy_ident_char(lx.s[i + n])) return false;
  lx.i = i + n;
  return true;
}

double parse_et(Lexer& lx) {
  double v = parse_cmp(lx);
  while (eat_word(lx, "et")) {
    double r = parse_cmp(lx);
    v = (v != 0.0 && r != 0.0) ? 1.0 : 0.0;
  }
  return v;
}

double parse_ou(Lexer& lx) {
  double v = parse_et(lx);
  while (eat_word(lx, "ou")) {
    double r = parse_et(lx);
    v = (v != 0.0 || r != 0.0) ? 1.0 : 0.0;
  }
  return v;
}

}

double eval_expr(const std::string& text, const Env& env) {
  expr::Lexer lx{text, env};
  double v = expr::parse_ou(lx);
  if (!lx.done()) expr::refuse_fortran_operator(lx);
  require(lx.done(), "fin d'expression inattendue dans '" + text + "'");
  return v;
}

struct Interp::Node {
  enum class Kind { Stmt, For, If } kind = Kind::Stmt;
  Statement stmt;
  std::string var;
  Statement spec;
  bool faire = false;
  std::string test;
  std::vector<Node> body, els;
  int line = 0;
};

namespace {
Statement join_operators(Statement out, const Env& env_);
}

Interp::Interp(Env& env, Sink sink) : env_(env), sink_(std::move(sink)) {
  loader_ = [](const std::string& name) {
    const std::string path = legacy_path(name);
    std::ifstream f(path);
    require(f.good(), "LIRE — fichier introuvable '" + name + "'");
    std::stringstream ss;
    ss << f.rdbuf();
    return ss.str();
  };
}

namespace {
bool is_delim(const Statement& st, const char* d) {
  return st.size() == 1 && !st[0].str && st[0].s == d;
}
}

std::vector<Interp::Node> Interp::parse(const std::vector<Statement>& sts, std::size_t& i,
                                        Until until) const {
  std::vector<Node> out;
  while (i < sts.size()) {
    if (until == Until::One && !out.empty()) return out;
    const Statement& st = sts[i];
    parse_line_ = st.empty() ? parse_line_ : st[0].line;
    if (is_delim(st, ">>")) {
      require(until == Until::Block, "'>>' sans '<<'");
      ++i;
      return out;
    }
    std::string head = st.empty() || st[0].str ? "" : upper(st[0].s);
    if (head == "POUR" || head == "FAIRE") {
      require(st.size() >= 2 && !st[1].str, "POUR/FAIRE invalide");
      Node n;
      n.kind = Node::Kind::For;
      n.line = st.empty() ? 0 : st[0].line;
      n.faire = head == "FAIRE";
      std::size_t k = 2;
      std::string first = st[1].s;
      auto eq = first.find('=');
      if (eq != std::string::npos) {
        n.var = lower(first.substr(0, eq));
        if (eq + 1 < first.size()) {
          n.spec.push_back({first.substr(eq + 1), false});
        }
      } else {
        n.var = lower(first);
        require(k < st.size() && st[k].s == "=", "POUR attend 'var = liste'");
        ++k;
      }
      require(!n.var.empty(), "POUR/FAIRE invalide");
      require(!keyword_blacklist().count(n.var),
              "nom de variable reserve '" + n.var + "'");
      for (; k < st.size(); ++k) n.spec.push_back(st[k]);
      require(!n.spec.empty(), "POUR attend 'var = liste'");
      ++i;
      if (i < sts.size() && is_delim(sts[i], "<<")) {
        ++i;
        n.body = parse(sts, i, Until::Block);
      } else {
        require(i < sts.size(), "POUR sans corps");
        n.body = parse(sts, i, Until::One);
      }
      out.push_back(std::move(n));
      continue;
    }
    if (head == "SI" || head.rfind("SI(", 0) == 0) {
      Node n;
      n.kind = Node::Kind::If;
      n.line = st.empty() ? 0 : st[0].line;
      Statement expanded;
      if (head != "SI") {
        expanded.push_back({"SI", false});
        expanded.push_back({st[0].s.substr(2), false});
        for (std::size_t k2 = 1; k2 < st.size(); ++k2) expanded.push_back(st[k2]);
      }
      const Statement& sv = head == "SI" ? st : expanded;
      std::size_t k = 1;
      int depth = 0;
      std::string test;
      for (; k < sv.size(); ++k) {
        const std::string& t = sv[k].s;
        for (char c : t) {
          if (c == '(') ++depth;
          if (c == ')') --depth;
        }
        if (!test.empty()) test += ' ';
        test += t;
        if (depth == 0) {
          ++k;
          break;
        }
      }
      require(depth == 0 && !test.empty(), "test SI mal parenthese");
      n.test = test;
      if (k < sv.size()) {
        Node inner;
        inner.kind = Node::Kind::Stmt;
        for (; k < sv.size(); ++k) inner.stmt.push_back(sv[k]);
        n.body.push_back(std::move(inner));
        ++i;
      } else {
        ++i;
        if (i < sts.size() && is_delim(sts[i], "<<")) {
          ++i;
          n.body = parse(sts, i, Until::Block);
        } else {
          require(i < sts.size(), "SI sans corps");
          n.body = parse(sts, i, Until::One);
        }
      }
      if (i < sts.size() && !sts[i].empty() && !sts[i][0].str &&
          upper(sts[i][0].s) == "SINON") {
        const Statement& sn = sts[i];
        if (sn.size() > 1) {
          Node inner;
          inner.kind = Node::Kind::Stmt;
          for (std::size_t k2 = 1; k2 < sn.size(); ++k2) inner.stmt.push_back(sn[k2]);
          n.els.push_back(std::move(inner));
          ++i;
        } else {
          ++i;
          if (i < sts.size() && is_delim(sts[i], "<<")) {
            ++i;
            n.els = parse(sts, i, Until::Block);
          } else {
            require(i < sts.size(), "SINON sans corps");
            n.els = parse(sts, i, Until::One);
          }
        }
      }
      out.push_back(std::move(n));
      continue;
    }
    Node n;
    n.kind = Node::Kind::Stmt;
    n.line = st.empty() ? 0 : st[0].line;
    n.stmt = st;
    out.push_back(std::move(n));
    ++i;
  }
  require(until != Until::Block, "'<<' sans '>>'");
  return out;
}

void Interp::fail_here() {
  if (error_.empty()) error_.push_back(where());
}

Interp::Flow Interp::exec(const std::vector<Node>& nodes) {
  for (const Node& n : nodes) {
    if (!stack_.empty()) stack_.back().line = n.line;
    if (line_error_ && !overlong_.empty() && overlong_.back().erase(n.line))
      line_error_(n.line,
                  "ligne coupee par la colonne 255 au milieu d'un mot ou d'une chaine : l'original n'en lit "
                  "que 255 caracteres et lit alors ce mot de facon erratique ; couper la ligne");
    try {
      const Flow f = exec_node(n);
      if (f != Flow::Normal) return f;
    } catch (...) {
      fail_here();
      throw;
    }
  }
  return Flow::Normal;
}

Interp::Flow Interp::exec_node(const Node& n) {
  {
    switch (n.kind) {
      case Node::Kind::For: {
        std::vector<double> values;
        const Statement sub = substitute(n.spec);
        std::size_t k = 0;
        auto val = [&](const Tok& t) { return eval_expr(t.s, env_); };
        if (n.faire) {
          std::vector<double> b;
          for (const Tok& t : sub)
            if (t.s != ",") b.push_back(val(t));
          require(b.size() >= 2 && b.size() <= 3, "FAIRE attend debut,fin[,pas]");
          double step = b.size() == 3 ? b[2] : 1.0;
          require(step != 0, "FAIRE — pas nul");
          if (step > 0)
            for (double v = b[0]; v <= b[1] + 1e-12; v += step) values.push_back(v);
          else
            for (double v = b[0]; v >= b[1] - 1e-12; v += step) values.push_back(v);
          bool broke2 = false;
          for (double v : values) {
            env_.scalars[n.var] = v;
            Flow f = exec(n.body);
            if (f == Flow::Break) {
              broke2 = true;
              break;
            }
            if (f == Flow::Return) return Flow::Return;
          }
          (void)broke2;
          break;
        }
        while (k < sub.size()) {
          if (sub[k].s == ",") {
            ++k;
            continue;
          }
          std::string low = lower(sub[k].s);
          if (!sub[k].str && env_.lists.count(low)) {
            for (double v : env_.lists.at(low)) values.push_back(v);
            ++k;
            continue;
          }
          double start = val(sub[k]);
          ++k;
          if (k < sub.size() && lower(sub[k].s) == "a") {
            ++k;
            require(k < sub.size(), "plage 'a' tronquee");
            double end = val(sub[k]);
            ++k;
            double step = 1;
            if (k + 1 < sub.size() + 1 && k < sub.size() && lower(sub[k].s) == "pas") {
              ++k;
              require(k < sub.size(), "PAS tronque");
              step = val(sub[k]);
              ++k;
            }
            require(step != 0, "PAS nul");
            if (step > 0)
              for (double v = start; v <= end + 1e-12; v += step) values.push_back(v);
            else
              for (double v = start; v >= end - 1e-12; v += step) values.push_back(v);
          } else {
            values.push_back(start);
          }
        }
        bool broke = false;
        for (double v : values) {
          env_.scalars[n.var] = v;
          Flow f = exec(n.body);
          if (f == Flow::Break) {
            broke = true;
            break;
          }
          if (f == Flow::Return) return Flow::Return;
        }
        (void)broke;
        break;
      }
      case Node::Kind::If: {
        require(n.test.find("/=") == std::string::npos,
                "expression logique non interpretable '" + n.test +
                    "' (l'original (v4.24) refuse /= dans un test : ecrire NON(a==b))");
        if (n.test.find("<>") != std::string::npos && warn_)
          warn_("SI " + n.test + " — l'original (v4.24) lit <> comme < puis > : le test vaut faux " +
                "(ecrire NON(a==b))");
        double t = eval_expr(n.test, env_);
        Flow f = (t != 0.0) ? exec(n.body) : exec(n.els);
        if (f != Flow::Normal) return f;
        break;
      }
      case Node::Kind::Stmt: {
        Flow f = exec_stmt(n.stmt);
        if (f != Flow::Normal) return f;
        break;
      }
    }
  }
  return Flow::Normal;
}

Interp::Flow Interp::exec_stmt(const Statement& st) {
  if (st.empty()) return Flow::Normal;
  std::string head = st[0].str ? "" : upper(st[0].s);

  if (head == "PASSER") return Flow::Continue;
  if (head == "BRISER") return Flow::Break;
  if (head == "RETOUR") return Flow::Return;
  if (head == "PAUSE") return Flow::Normal;

  if (head == "DIM") {
    require(st.size() >= 2 && !st[1].str, "DIM invalide");
    const std::string& t = st[1].s;
    auto p = t.find('(');
    require(p != std::string::npos && t.back() == ')', "DIM attend nom(n)");
    std::string name = lower(t.substr(0, p));
    require(!keyword_blacklist().count(name), "nom reserve '" + name + "'");
    double n = eval_expr(t.substr(p + 1, t.size() - p - 2), env_);
    long sz = std::lround(n);
    require(sz >= 1, "dimension de tableau invalide");
    env_.arrays[name].assign(static_cast<std::size_t>(sz), 0.0);
    return Flow::Normal;
  }

  if (head == "ECRIRE" || head == "EC") {
    std::string outl;
    std::string group;
    bool open = false, joined = false;
    char forced = 0;
    auto close = [&]() {
      if (open) outl += ' ' + group + ' ';
      group.clear();
      open = joined = false;
    };
    const Statement sub = substitute(st);
    for (std::size_t k = 1; k < sub.size(); ++k) {
      const Tok& t = sub[k];
      if (!t.str && t.s == ",") {
        joined = open;
        continue;
      }
      if (!t.str && (t.s == "%" || t.s == "&")) {
        close();
        forced = t.s[0];
        continue;
      }
      if (!t.str && is_legacy_number(t.s) && forced) {
        const double v = legacy_num(t.s);
        if (forced == '&') {
          outl += ecrire_number(v, 0, long_reel_);
        } else {
          std::string d = std::to_string(static_cast<long long>(std::trunc(std::clamp(v, -1e7, 1e7))));
          outl += d.size() > static_cast<std::size_t>(long_entier_)
                      ? std::string(static_cast<std::size_t>(long_entier_), '*')
                      : std::string(static_cast<std::size_t>(long_entier_) - d.size(), ' ') + d;
        }
        forced = 0;
        continue;
      }
      if (!t.str && is_legacy_number(t.s)) {
        const double v = legacy_num(t.s);
        if (ecrire_stops_legacy(v) && warn_)
          warn_("ECRIRE — valeur " + fmt_num(v) +
                " : l'original (v4.24) s'arrete sur l'ecriture d'une valeur de 2**31 ou plus en valeur absolue");
        if (open && !joined) close();
        if (open) group += sep_liste_;
        group += ecrire_number(v, long_entier_, long_reel_);
        open = true;
        joined = false;
        continue;
      }
      close();
      if (t.str) {
        outl += t.s;
      } else {
        outl += ' ' + t.s + ' ';
      }
    }
    close();
    if (echo_) echo_(outl);
    return Flow::Normal;
  }

  if (head == "LONG" && st.size() >= 3 && !st[1].str &&
      (upper(st[1].s) == "ENTIER" || upper(st[1].s) == "REEL")) {
    const double n = eval_expr(substitute(Statement{st[2]})[0].s, env_);
    require(n > 0, "LONG " + upper(st[1].s) + " attend une longueur positive");
    (upper(st[1].s) == "ENTIER" ? long_entier_ : long_reel_) = static_cast<int>(n);
    return Flow::Normal;
  }
  if (head == "SEP_LISTE" && st.size() >= 2 && st[1].str && !st[1].s.empty()) {
    sep_liste_ = st[1].s[0];
    return Flow::Normal;
  }

  if (head == "LIRE") {
    require(st.size() >= 2, "LIRE invalide");
    if (!st[1].str && upper(st[1].s) == "CONSOLE") return Flow::Normal;
    require(st[1].str, "LIRE attend un nom de fichier entre quotes");
    require(lire_depth_ < 19, "LIRE imbrique trop profondement (20 fichiers au plus, le jeu compris)");
    std::string text = loader_(st[1].s);
    if (read_filter_) text = read_filter_(text);
    ++lire_depth_;
    Flow f;
    try {
      f = run_nodes(text, st[1].s);
    } catch (...) {
      --lire_depth_;
      throw;
    }
    --lire_depth_;
    (void)f;
    return Flow::Normal;
  }

  {
    std::string lhs;
    Statement rhs;
    if (st.size() >= 3 && !st[0].str && !st[1].str && st[1].s == "=") {
      lhs = st[0].s;
      for (std::size_t k = 2; k < st.size(); ++k) rhs.push_back(st[k]);
    } else if (st.size() >= 2 && !st[0].str && !st[1].str && st[1].s.size() >= 2 &&
               st[1].s[0] == '=' && st[1].s[1] != '=' &&
               legacy_ident_start(st[0].s[0])) {
      bool ident = true;
      for (char c : st[0].s)
        if (!(legacy_ident_char(c) || c == '(' || c == ')')) ident = false;
      if (ident) {
        lhs = st[0].s;
        rhs.push_back({st[1].s.substr(1), false});
        for (std::size_t k = 2; k < st.size(); ++k) rhs.push_back(st[k]);
      }
    }
    if (lhs.empty() && st.size() >= 1 && !st[0].str) {
      const std::string& t = st[0].s;
      auto p = t.find('=');
      if (p != std::string::npos && p > 0 && t.find("==") == std::string::npos &&
          t[p - 1] != '<' && t[p - 1] != '>' && t[p - 1] != '/') {
        std::string cand = t.substr(0, p);
        bool ident = legacy_ident_start(cand[0]);
        for (char c : cand)
          if (!(legacy_ident_char(c) || c == '(' || c == ')')) ident = false;
        if (ident) {
          lhs = cand;
          if (p + 1 < t.size()) rhs.push_back({t.substr(p + 1), false});
          for (std::size_t k = 1; k < st.size(); ++k) rhs.push_back(st[k]);
        }
      }
    }
    if (!lhs.empty()) {
      do_assign(lhs, rhs);
      return Flow::Normal;
    }
  }

  sink_(join_operators(substitute(st), env_));
  return Flow::Normal;
}

void Interp::do_assign(const std::string& lhs_raw, const Statement& rhs) {
  std::string lhs = lower(lhs_raw);
  auto p = lhs.find('(');
  if (p != std::string::npos) {
    require(lhs.back() == ')', "affectation indicee invalide");
    std::string name = lhs.substr(0, p);
    auto it = env_.arrays.find(name);
    require(it != env_.arrays.end(), "tableau non declare '" + name + "' (DIM)");
    long idx = std::lround(eval_expr(lhs.substr(p + 1, lhs.size() - p - 2), env_));
    require(idx >= 1 && idx <= static_cast<long>(it->second.size()),
            "indice hors bornes pour '" + name + "'");
    require(rhs.size() == 1 && !rhs[0].str, "affectation indicee attend une valeur");
    it->second[static_cast<std::size_t>(idx - 1)] = eval_expr(rhs[0].s, env_);
    return;
  }
  require(!keyword_blacklist().count(lhs), "nom de variable reserve '" + lhs + "'");
  bool is_list = false;
  for (const Tok& t : rhs) {
    std::string low = lower(t.s);
    if (t.s == "," || low == "a" || low == "vide" || env_.lists.count(low)) is_list = true;
  }
  if (rhs.size() > 1) {
    bool all_val = true;
    for (const Tok& t : rhs) {
      if (t.s == "," || lower(t.s) == "a" || lower(t.s) == "pas") continue;
      if (t.str) all_val = false;
    }
    if (all_val) is_list = true;
  }
  if (is_list) {
    std::vector<double> vals;
    std::size_t k = 0;
    const Statement sub = substitute(rhs);
    while (k < sub.size()) {
      if (sub[k].s == ",") {
        ++k;
        continue;
      }
      if (lower(sub[k].s) == "vide") {
        ++k;
        continue;
      }
      std::string low = lower(sub[k].s);
      if (!sub[k].str && env_.lists.count(low)) {
        for (double v : env_.lists.at(low)) vals.push_back(v);
        ++k;
        continue;
      }
      double start = eval_expr(sub[k].s, env_);
      ++k;
      if (k < sub.size() && lower(sub[k].s) == "a") {
        ++k;
        require(k < sub.size(), "plage 'a' tronquee");
        double end = eval_expr(sub[k].s, env_);
        ++k;
        double step = 1;
        if (k < sub.size() && lower(sub[k].s) == "pas") {
          ++k;
          require(k < sub.size(), "PAS tronque");
          step = eval_expr(sub[k].s, env_);
          ++k;
        }
        require(step != 0, "PAS nul");
        if (step > 0)
          for (double v = start; v <= end + 1e-12; v += step) vals.push_back(v);
        else
          for (double v = start; v >= end - 1e-12; v += step) vals.push_back(v);
      } else {
        vals.push_back(start);
      }
    }
    env_.lists[lhs] = std::move(vals);
    env_.scalars.erase(lhs);
    return;
  }
  require(rhs.size() == 1 && !rhs[0].str, "affectation invalide pour '" + lhs + "'");
  env_.scalars[lhs] = eval_expr(rhs[0].s, env_);
  env_.lists.erase(lhs);
}

namespace {
Statement join_operators(Statement out, const Env& env_) {
  (void)env_;
  auto num_tok = [](const Tok& t) { return !t.str && t.s != "," && is_legacy_number(t.s); };
  for (std::size_t k = 0; k + 1 < out.size(); ++k) {
    if (out[k].str || (out[k].s != "-" && out[k].s != "+") || !num_tok(out[k + 1])) continue;
    if (k > 0 && num_tok(out[k - 1])) continue;
    out[k + 1].s = (out[k].s == "-" ? "-" : "") + out[k + 1].s;
    if (out[k + 1].s.rfind("--", 0) == 0) out[k + 1].s = out[k + 1].s.substr(2);
    out.erase(out.begin() + static_cast<long>(k));
  }
  return out;
}
}

Statement Interp::substitute(const Statement& st) const {
  Statement out;
  for (const Tok& t : st) {
    if (t.str || t.s == "," || t.s == "<<" || t.s == ">>") {
      out.push_back(t);
      continue;
    }
    if (is_legacy_number(t.s)) {
      std::string s = t.s;
      bool d = false;
      for (char& c : s)
        if (c == 'd' || c == 'D') {
          c = 'e';
          d = true;
        }
      Tok n = t;
      n.s = d ? s : t.s;
      out.push_back(n);
      continue;
    }
    std::string low = lower(t.s);
    bool pure_ident = legacy_ident_start(t.s[0]);
    for (char c : t.s)
      if (!legacy_ident_char(c)) pure_ident = false;
    if (pure_ident) {
      if (keyword_blacklist().count(low) && t.s[0] != '$') {
        out.push_back(t);
        continue;
      }
      if (env_.has_scalar(low)) {
        Tok n = t;
        n.s = fmt_num(env_.scalar(low));
        n.raw.clear();
        out.push_back(n);
        continue;
      }
      auto lt = env_.lists.find(low);
      if (lt != env_.lists.end()) {
        for (std::size_t k = 0; k < lt->second.size(); ++k) {
          Tok n = t;
          n.raw.clear();
          n.s = ",";
          if (k > 0) out.push_back(n);
          n.s = fmt_num(lt->second[k]);
          out.push_back(n);
        }
        continue;
      }
      out.push_back(t);
      continue;
    }
    bool has_expr_char = false;
    for (char c : t.s)
      if (c == '+' || c == '-' || c == '*' || c == '/' || c == '(' || c == '$') has_expr_char = true;
    if (has_expr_char) {
      try {
        double v = eval_expr(t.s, env_);
        Tok n = t;
        n.s = fmt_num(v);
        n.raw.clear();
        out.push_back(n);
        continue;
      } catch (const Error&) {
      }
    }
    out.push_back(t);
  }
  return out;
}

bool Interp::scan(const std::string& text, const Sink& fn) const {
  std::vector<std::string> read;
  std::set<std::string> quoted;
  std::function<bool(const std::string&, int)> walk = [&](const std::string& t, int depth) {
    const std::string body = t.rfind("\xEF\xBB\xBF", 0) == 0 ? t.substr(3) : t;
    std::vector<Statement> sts;
    try {
      sts = lex(body);
    } catch (...) {
      return false;
    }
    for (const Statement& st : sts) {
      if (st.empty()) continue;
      fn(st);
      if (upper(st[0].s) != "LIRE" || st[0].str) {
        for (const Tok& k : st)
          if (k.str) quoted.insert(k.s);
        continue;
      }
      if (st.size() < 2 || !st[1].str || st[1].s.find_first_of("$%") != std::string::npos)
        return false;
      if (depth >= 19) return false;
      std::string sub;
      try {
        sub = loader_(st[1].s);
      } catch (...) {
        return false;
      }
      if (read_filter_) sub = read_filter_(sub);
      read.push_back(st[1].s);
      if (!walk(sub, depth + 1)) return false;
    }
    return true;
  };
  if (!walk(text, 0)) return false;
  for (const std::string& r : read)
    if (quoted.count(r)) return false;
  return true;
}

Interp::Flow Interp::run_nodes(const std::string& text_in, const std::string& file) {
  std::string text = text_in.rfind("\xEF\xBB\xBF", 0) == 0 ? text_in.substr(3) : text_in;
  stack_.push_back({file, 0});
  {
    std::set<int> cut_words;
    for (const LineCut& c : line_cuts(text)) {
      if (c.inside) cut_words.insert(c.line);
      else if (warn_)
        warn_("ligne " + std::to_string(c.line) + " — " + std::to_string(c.length) +
              " caracteres : l'original n'en lit que les 255 premiers, la suite est ignoree");
    }
    overlong_.push_back(std::move(cut_words));
  }
  struct PopLongs {
    std::vector<std::set<int>>& v;
    ~PopLongs() { v.pop_back(); }
  } pop_longs{overlong_};
  try {
    if (warn_)
      for (const auto& [line, chars] : forbidden_characters(text))
        warn_("ligne " + std::to_string(line) + " — caractere(s) « " + chars +
              " » refuse(s) par l'original (v4.24) hors chaine et commentaire");
    std::vector<Statement> sts = split_header_loops(lex(text));
    std::size_t i = 0;
    parse_line_ = 0;
    std::vector<Node> nodes;
    try {
      nodes = parse(sts, i, Until::End);
    } catch (...) {
      stack_.back().line = parse_line_;
      fail_here();
      throw;
    }
    const Flow f = exec(nodes);
    stack_.pop_back();
    return f;
  } catch (...) {
    stack_.pop_back();
    throw;
  }
}

void Interp::run(const std::string& text, const std::string& file) {
  error_.clear();
  run_nodes(text, file);
}

}
