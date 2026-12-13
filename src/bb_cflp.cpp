// =============================================================================
// SQUELETTE ETUDIANT -- bb_cflp.cpp : TP Branch-and-Bound -- localisation de data centers (CFLP)
//
// Gurobi n'est utilise ici que comme SOLVEUR DE PL (relaxations des noeuds).
// L'arbre de recherche (parcours, branchement, elagage, incumbent) est ecrit a la main.
//
// Modele (y_j binaire : site j ouvert ; x_ij dans [0,1] : part de la demande de la zone i servie par le site j)
//   min  sum_j r_j y_j + sum_ij c_ij x_ij
//   (1)  sum_j x_ij = 1                   pour toute zone i
//   (2)  sum_i d_i x_ij <= Q_j y_j        pour tout site j
//   (3)  x_ij <= y_j                      pour tout i, j   (renforcement, optionnel)
//
// Usage : ./bb_cflp instance.txt [options]      (voir usage() en bas du fichier)
// =============================================================================
#include "gurobi_c++.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;

static const double INF = numeric_limits<double>::infinity();
static const double EPS_ENTIER = 1e-6;   // une valeur est entiere si |v - arrondi(v)| <= EPS_ENTIER
[[maybe_unused]] static const double EPS_ELAGAGE = 1e-6;  // on elague si borne >= incumbent - EPS_ELAGAGE

// =============================================================================
// 1. Donnees  (fourni)
// =============================================================================
struct Instance {
  string nom;
  int m = 0;                  // nombre de zones de livraison   (indices i = 0..m-1)
  int n = 0;                  // nombre de sites candidats      (indices j = 0..n-1)
  vector<double> Q, r, d;     // Q[j], r[j] : capacite et cout fixe du site j ; d[i] : demande de la zone i
  vector<vector<double>> c;   // c[i][j] : cout annuel de desserte integrale de la zone i depuis le site j
};

Instance lireInstance(const string& chemin) {
  ifstream in(chemin);
  if (!in) throw runtime_error("Impossible d'ouvrir " + chemin);
  Instance I;
  size_t p = chemin.find_last_of("/\\");
  I.nom = (p == string::npos) ? chemin : chemin.substr(p + 1);
  in >> I.m >> I.n;
  I.Q.resize(I.n);
  I.r.resize(I.n);
  I.d.resize(I.m);
  I.c.assign(I.m, vector<double>(I.n));
  for (int j = 0; j < I.n; ++j) in >> I.Q[j] >> I.r[j];
  for (int i = 0; i < I.m; ++i) in >> I.d[i];
  for (int i = 0; i < I.m; ++i)
    for (int j = 0; j < I.n; ++j) in >> I.c[i][j];
  if (!in) throw runtime_error("Fichier d'instance mal forme : " + chemin);
  return I;
}

// =============================================================================
// 2. Modele Gurobi
// =============================================================================
struct Modele {
  vector<GRBVar> y;
  vector<vector<GRBVar>> x;
};

// Construit le modele dans `model`. typeY = GRB_CONTINUOUS (relaxation) ou GRB_BINARY (MIP).
// inegalitesVUB : ajoute ou non les contraintes (3).
Modele construireModele(GRBModel& model, const Instance& I, char typeY, bool inegalitesVUB) {
  const int n = I.n, m = I.m;
  Modele M;
  M.y.resize(n);
  M.x.assign(m, vector<GRBVar>(n));

  // TODO [S1.1-Q2] : creer les variables y_j (bornes [0,1], cout r_j), x_ij (bornes [0,1], cout c_ij)
  //                puis les contraintes (1), (2) et (3) ; (3) x_ij <= y_j n'est ajoutee que si inegalitesVUB est vrai.
  //                Rappel : GRBLinExpr, model.addConstr(...)

  // variables y_j
  for(int j = 0; j < n; ++j){
    M.y[j] = model.addVar(0.0, 1.0, I.r[j], typeY, "var y_" + j);
  }

  // variables x_ij
  for(int i = 0; i < m; ++i){
    for(int j = 0; j < n; ++j){
      M.x[i][j] = model.addVar(0.0, 1.0, 0.0, GRB_CONTINUOUS, "var x_" + i + j);
    }
  }
  
  // contrainte (1)
  for (int i = 0; i < n; ++i) {
    GRBLinExpr somme = 0;
    for (int j = 0; j < m; ++j) {
        somme += x[i][j];
    }
    model.addConstr(somme == 1.0, "contrainte demande de la zone " + i);
  }

  // contrainte (2)
  for (int j = 0; j < m; ++j) {
    GRBLinExpr somme = 0;
    for (int i = 0; i < n; ++i) {
        somme += x[i][j]*I.d[i];
    }
    model.addConstr(somme <= I.Q[j]*M.y[j], "contrainte capacite du site " + j);
  }

  // contrainte (3)
  if(inegalitesVUB){
    for (int j = 0; j < m; ++j) {
      for (int i = 0; i < n; ++i) {
        model.addConstr(M.x[i][j] <= M.y[j], "contrainte ouverture du site " + j);
      }
    }
  }
  
  //throw runtime_error("A completer : S1.1-Q2");

  model.update();
  return M;
}

struct SolutionPL {
  bool realisable = false;
  double obj = INF;
  vector<double> y;   // valeurs de y dans la solution de la relaxation
};

// Relaxation lineaire dont on modifie les bornes de y a chaque noeud.
// UN SEUL modele Gurobi est construit : on change seulement les bornes puis on re-optimise,
// ce qui permet a Gurobi de repartir de la base du noeud precedent (redemarrage a chaud).
class RelaxationPL {
 public:
  RelaxationPL(const Instance& I, GRBEnv& env, bool vub) : I_(I), model_(env) {
    M_ = construireModele(model_, I, GRB_CONTINUOUS, vub);
    model_.set(GRB_IntParam_OutputFlag, 0);
    model_.set(GRB_IntParam_Presolve, 0);  // sinon Gurobi reconstruit un modele reduit a chaque appel
    model_.set(GRB_IntParam_Method, 1);    // simplexe dual : adapte au changement de bornes
    model_.set(GRB_IntParam_Threads, 1);
  }

  // fix[j] = -1 : y_j libre dans [0,1] ; 0 : y_j fixe a 0 ; 1 : y_j fixe a 1.
  SolutionPL resoudre(const vector<int>& fix) {
    SolutionPL s;
    // TODO [S1.1-Q4] : imposer les bornes de y selon fix (attributs LB et UB), optimiser, lire le
    //                statut. Infaisable -> renvoyer s (realisable=false). Optimal -> remplir s.

    for(int j = 0; j < fix.size(); ++j){
      if(fix[j] != -1){
        s.y[j] = fix[j];
        M_.y[j].set(GRB_DoubleAttr_LB, fix[j]);
        M_.y[j].set(GRB_DoubleAttr_UB, fix[j]);
      }
    }

    model_.optimize();
    int status = model_.get(GRB_IntAttr_Status);
    if(status == 2){ // 2 = OPTIMAL, 3 = INFEASIBLE, 4 = INF_OR_UNBD
      s.realisable = true;
      s.obj = model_.get(GRB_DoubleAttr_ObjVal);
    }
     
    //throw runtime_error("A completer : S1.1-Q4");
    return s;
  }

  // Valeur de x_ij dans la derniere relaxation resolue.
  double valeurX(int i, int j) const { return M_.x[i][j].get(GRB_DoubleAttr_X); }

  // Demande totale servie par le site j dans la derniere relaxation resolue.
  double charge(int j) const {
    double c = 0;
    for (int i = 0; i < I_.m; ++i) c += I_.d[i] * valeurX(i, j);
    return c;
  }

  long nbLP() const { return nbLP_; }

 private:
  const Instance& I_;
  GRBModel model_;
  Modele M_;
  long nbLP_ = 0;
};

// =============================================================================
// 3. Branch-and-bound
// =============================================================================
enum class Parcours { PROFONDEUR, MEILLEUR };                     // pile  /  meilleure borne
enum class Branchement { PREMIER, PLUS_FRACTIONNAIRE, COUT_FIXE, FORT };  // regle de choix de y_k

struct Options {
  Parcours parcours = Parcours::PROFONDEUR;
  Branchement branchement = Branchement::PLUS_FRACTIONNAIRE;
  bool vub = true;               // contraintes (3) dans la relaxation
  bool heuristique = true;       // incumbent initial + heuristique d'arrondi
  bool ouvrirDabord = true;      // explorer d'abord la branche y_k = 1
  double tempsMax = 300.0;       // secondes
  long freqLog = 0;              // affiche une ligne tous les freqLog noeuds (0 : jamais)
  bool trace = false;            // affiche chaque noeud (pour dessiner l'arbre a la main)
  bool propagation = false;      // (reserve : non utilise)
  bool racine = false;           // ne resout que la relaxation (eventuellement avec --fixer) puis s'arrete
  string fixer;                  // avec --racine : ex. "..1." fixe y_2 = 1 (. libre, 0 ferme, 1 ouvert)
  bool seulGurobi = false;       // ne lance que Gurobi (pas notre B&B)
  bool gurobi = false;           // lance aussi le MIP de Gurobi (comparaison)
};

struct Noeud {
  vector<int> fix;   // -1 libre, 0 ferme, 1 ouvert
  double borne;      // valeur de la relaxation du pere (borne inferieure valide pour ce noeud)
  int prof;
};

struct Resultat {
  double ub = INF;          // meilleure solution connue (incumbent)
  double lb = -INF;         // meilleure borne inferieure prouvee
  double borneRacine = -INF;  // valeur de la relaxation a la racine
  vector<int> y;            // sites ouverts dans l'incumbent
  long noeuds = 0;          // relaxations resolues dans l'arbre
  long elagBorne = 0, elagInfaisable = 0, nbIncumbents = 0;
  long nbLP = 0;            // appels totaux au solveur LP (arbre + heuristiques)
  double temps = 0;
  bool optimal = false;
};

// Choix de la variable de branchement : renvoie l'indice k d'un y_k fractionnaire, -1 si y est entier.
int choisirVariable(const Instance& I, const vector<double>& y, Branchement regle) {
  int meilleur = -1;
  double meilleurScore = -1.0;
  for (int j = 0; j < I.n; ++j) {
    double frac = min(y[j], 1.0 - y[j]);   // distance a l'entier le plus proche
    if (frac <= EPS_ENTIER) continue;
    double score = 0.0;
    // TODO [S1.2-Q1] : score = frac (variable la plus fractionnaire). Garder le plus grand score.
    score = frac;

    throw runtime_error("A completer : S1.2-Q1");
    // TODO [S2.1-Q2] : ajouter les regles PREMIER (plus petit indice) et COUT_FIXE (frac * r_j)
    // (rien a faire avant la seance concernee)
    if (score > meilleurScore) {
      meilleurScore = score;
      meilleur = j;
    }
  }
  return meilleur;
}


// Choix du prochain noeud a explorer dans la liste des noeuds ouverts.
size_t choisirNoeud(const vector<Noeud>& ouverts, Parcours p) {
  size_t k = ouverts.size() - 1;   // profondeur d'abord : dernier insere
  // TODO [S2.1-Q3] : si p == MEILLEUR, choisir le noeud de plus petite borne (a egalite : le plus profond)
  // (rien a faire avant la seance concernee)
  return k;
}

// Heuristique primale : on ouvre tous les sites ou y*_i > 0 (la solution LP reste realisable),
// on re-optimise x, puis on ferme les sites ouverts qui ne servent aucune demande.
void heuristiqueArrondi(const Instance& I, RelaxationPL& pl, const vector<double>& y, Resultat& R,
                        long noeud) {
  // TODO [S2.1-Q4] : implementer l'heuristique decrite ci-dessus (voir l'enonce)
  // (rien a faire avant la seance concernee)
}

double borneGlobale(const vector<Noeud>& ouverts) {
  double b = INF;
  for (const Noeud& nd : ouverts) b = min(b, nd.borne);
  return b;
}

string texteNombre(double v) {
  ostringstream os;
  os << fixed << setprecision(2) << v;
  return os.str();
}

string texteVecteur(const vector<int>& v) {
  string r;
  for (int a : v) r += (a < 0 ? '.' : char('0' + a));
  return r;
}

string texteVecteur(const vector<double>& v) {
  ostringstream os;
  os << fixed << setprecision(2);
  for (size_t i = 0; i < v.size(); ++i) os << (i ? " " : "") << v[i];
  return os.str();
}

// ---- Trace de l'arbre (fournie) : format lu par outils/visualiser_arbre.jl ----
void tracerNoeud(int id, const Noeud& nd, const SolutionPL& s) {
  cout << "  N" << id << " prof=" << nd.prof << " fix=" << texteVecteur(nd.fix) << " : "
       << (s.realisable ? "z = " + texteNombre(s.obj) + "  y = [" + texteVecteur(s.y) + "]"
                        : string("relaxation infaisable"))
       << endl;
}

void tracerElagage(const Noeud& nd, const string& raison) {   // noeud elague sans resoudre de LP
  cout << "  N- prof=" << nd.prof << " fix=" << texteVecteur(nd.fix) << " : elague sans LP ("
       << raison << ")" << endl;
}

void tracerBranchement(int k) { cout << "      -> branchement sur y_" << k << endl; }

Resultat branchAndBound(const Instance& I, GRBEnv& env, const Options& opt) {
  using horloge = chrono::steady_clock;
  const auto t0 = horloge::now();
  auto ecoule = [&]() { return chrono::duration<double>(horloge::now() - t0).count(); };

  RelaxationPL pl(I, env, opt.vub);
  Resultat R;
  const int n = I.n;
  vector<Noeud> ouverts;
  bool tempsDepasse = false;

  // Incumbent initial : tous les sites ouverts (realisable des que sum Q >= sum d)
  if (opt.heuristique) {
    SolutionPL s = pl.resoudre(vector<int>(n, 1));
    if (s.realisable) {
      R.ub = s.obj;
      R.y.assign(n, 1);
      ++R.nbIncumbents;
    }
  }

  ouverts.push_back({vector<int>(n, -1), -INF, 0});   // racine : aucun site fixe

  // TODO [S1.2-Q2] : boucle principale. Tant qu'il reste des noeuds ouverts : en extraire un,
  //   l'elaguer si sa borne >= incumbent, resoudre sa relaxation, elaguer (infaisable / borne),
  //   mettre a jour l'incumbent si y est entier, sinon brancher sur y_k = 0 et y_k = 1.
  //   Respecter opt.ouvrirDabord pour l'ordre d'insertion des fils.
  //   Si opt.trace : appeler tracerNoeud / tracerElagage / tracerBranchement (fournies, cf. visualiser_arbre.jl).
  //   (S2.1 : appeler choisirNoeud(...) pour extraire le noeud et heuristiqueArrondi(...) si opt.heuristique.)

  while(!ouverts.empty()){
    if(ouverts.front().borne >= R.ub){
      v.erase(0);
    }
    // resouodre relaxation
    
  }

  throw runtime_error("A completer : S1.2-Q2");

  R.temps = ecoule();
  R.nbLP = pl.nbLP();
  R.optimal = !tempsDepasse;
  if (R.optimal)
    R.lb = R.ub;
  else
    R.lb = min(R.ub, borneGlobale(ouverts));

  // Verification independante : on recalcule le cout de l'incumbent a partir des x et on teste (1), (2)
  if (!R.y.empty()) {
    SolutionPL s = pl.resoudre(R.y);
    double cout_ = 0, viol = 0;
    for (int j = 0; j < n; ++j) cout_ += I.r[j] * R.y[j];
    for (int j = 0; j < n; ++j)
      for (int i = 0; i < I.m; ++i) cout_ += I.c[i][j] * pl.valeurX(i, j);
    for (int i = 0; i < I.m; ++i) {
      double somme = 0;
      for (int j = 0; j < n; ++j) somme += pl.valeurX(i, j);
      viol = max(viol, fabs(somme - 1.0));
    }
    for (int j = 0; j < n; ++j) viol = max(viol, pl.charge(j) - I.Q[j] * R.y[j]);
    cout << "  [verification] cout recalcule = " << cout_ << " (LP : " << s.obj
         << "), violation max = " << viol << endl;
  }
  return R;
}

// =============================================================================
// 4. Comparaison avec le branch-and-cut de Gurobi (fourni)
// =============================================================================
void resoudreAvecGurobi(const Instance& I, GRBEnv& env, const Options& opt, bool nu) {
  GRBModel model(env);
  construireModele(model, I, GRB_BINARY, opt.vub);
  model.set(GRB_IntParam_OutputFlag, 0);
  model.set(GRB_IntParam_Threads, 1);
  model.set(GRB_DoubleParam_TimeLimit, opt.tempsMax);
  if (nu) {   // "branch-and-bound nu" : on coupe les composantes autres que l'arbre
    model.set(GRB_IntParam_Presolve, 0);
    model.set(GRB_IntParam_Cuts, 0);
    model.set(GRB_DoubleParam_Heuristics, 0.0);
  }
  model.optimize();
  int st = model.get(GRB_IntAttr_Status);
  cout << "GUROBI;" << I.nom << ";" << (nu ? "nu" : "defaut") << ";" << st << ";";
  if (st == GRB_OPTIMAL || st == GRB_TIME_LIMIT)
    cout << fixed << setprecision(2) << model.get(GRB_DoubleAttr_ObjVal) << ";"
         << model.get(GRB_DoubleAttr_ObjBound) << ";" << defaultfloat
         << (long)model.get(GRB_DoubleAttr_NodeCount) << ";" << fixed << setprecision(2)
         << model.get(GRB_DoubleAttr_Runtime);
  cout << defaultfloat << endl;
}

// =============================================================================
// 5. Programme principal (fourni)
// =============================================================================
void usage() {
  cout << "Usage : ./bb_cflp instance.txt [options]\n"
          "  --parcours dfs|best        parcours de l'arbre            (defaut : dfs)\n"
          "  --branchement premier|frac|cout   regle de branchement  (defaut : frac)\n"
          "  --trace                    affiche chaque noeud (arbre a dessiner)\n"
          "  --racine [--fixer ..1.]    resout une seule relaxation (S1.1/S1.2) ; . libre, 0 ferme, 1 ouvert\n"
          "  --gurobi-seul              ne lance que Gurobi (defaut et \"nu\")\n"
          "  --sans-vub                 retire les contraintes (3) de la relaxation\n"
          "  --sans-heur                desactive incumbent initial et heuristique d'arrondi\n"
          "  --zero-dabord              explore d'abord la branche y_k = 0\n"
          "  --temps S                  limite de temps en secondes    (defaut : 300)\n"
          "  --log N                    une ligne de suivi tous les N noeuds\n"
          "  --gurobi                   lance aussi Gurobi (defaut et \"nu\") pour comparer\n";
}

int main(int argc, char** argv) {
  try {
    if (argc < 2) {
      usage();
      return 1;
    }
    Options opt;
    const string chemin = argv[1];
    for (int a = 2; a < argc; ++a) {
      string s = argv[a];
      auto suivant = [&]() -> string {
        if (a + 1 >= argc) throw runtime_error("valeur manquante apres " + s);
        return argv[++a];
      };
      if (s == "--parcours") {
        string v = suivant();
        opt.parcours = (v == "best") ? Parcours::MEILLEUR : Parcours::PROFONDEUR;
      } else if (s == "--branchement") {
        string v = suivant();
        opt.branchement = (v == "premier") ? Branchement::PREMIER
                          : (v == "cout")  ? Branchement::COUT_FIXE
                          : (v == "fort")  ? Branchement::FORT
                                           : Branchement::PLUS_FRACTIONNAIRE;
      } else if (s == "--sans-vub") {
        opt.vub = false;
      } else if (s == "--sans-heur") {
        opt.heuristique = false;
      } else if (s == "--zero-dabord") {
        opt.ouvrirDabord = false;
      } else if (s == "--temps") {
        opt.tempsMax = atof(suivant().c_str());
      } else if (s == "--log") {
        opt.freqLog = atol(suivant().c_str());
      } else if (s == "--racine") {
        opt.racine = true;
      } else if (s == "--fixer") {
        opt.fixer = suivant();
      } else if (s == "--gurobi-seul") {
        opt.gurobi = opt.seulGurobi = true;
        opt.propagation = true;
      } else if (s == "--trace") {
        opt.trace = true;
      } else if (s == "--gurobi") {
        opt.gurobi = true;
      } else {
        usage();
        return 1;
      }
    }

    Instance I = lireInstance(chemin);
    GRBEnv env = GRBEnv(true);
    env.set(GRB_IntParam_OutputFlag, 0);
    env.start();

    cout << "Instance " << I.nom << " : " << I.n << " sites, " << I.m << " zones" << endl;

    if (opt.racine) {   // S1.1 / S1.2 : resolution d'une seule relaxation, sans arbre
      vector<int> fix(I.n, -1);
      for (int j = 0; j < I.n && j < (int)opt.fixer.size(); ++j)
        fix[j] = (opt.fixer[j] == '0') ? 0 : (opt.fixer[j] == '1') ? 1 : -1;
      RelaxationPL pl(I, env, opt.vub);
      SolutionPL s = pl.resoudre(fix);
      if (!s.realisable) {
        cout << "RACINE;" << I.nom << ";" << texteVecteur(fix) << ";infaisable" << endl;
      } else {
        cout << "RACINE;" << I.nom << ";" << texteVecteur(fix) << ";z=" << texteNombre(s.obj)
             << ";y=[" << texteVecteur(s.y) << "]" << endl;
      }
      return 0;
    }

    if (opt.seulGurobi) {
      resoudreAvecGurobi(I, env, opt, false);
      resoudreAvecGurobi(I, env, opt, true);
      return 0;
    }
    Resultat R = branchAndBound(I, env, opt);

    cout << "Sites ouverts :";
    for (int j = 0; j < I.n; ++j)
      if (!R.y.empty() && R.y[j] == 1) cout << " " << j;
    cout << endl;
    cout << "RESULTAT;" << I.nom << ";" << (opt.parcours == Parcours::PROFONDEUR ? "dfs" : "best")
         << ";"
         << (opt.branchement == Branchement::PREMIER        ? "premier"
             : opt.branchement == Branchement::COUT_FIXE    ? "cout"
             : opt.branchement == Branchement::FORT         ? "fort"
                                                            : "frac")
         << ";" << opt.vub << ";" << opt.heuristique << ";" << opt.ouvrirDabord << ";"
         << opt.propagation << ";"
         << (R.optimal ? "optimal" : "limite_temps") << ";" << fixed << setprecision(2) << R.ub
         << ";" << (R.borneRacine > -INF ? R.borneRacine : 0.0) << defaultfloat << ";" << R.noeuds
         << ";" << R.nbLP << ";" << R.elagBorne << ";" << R.elagInfaisable << ";" << fixed
         << setprecision(2) << R.temps << defaultfloat << endl;

    if (opt.gurobi) {
      resoudreAvecGurobi(I, env, opt, false);
      resoudreAvecGurobi(I, env, opt, true);
    }
  } catch (GRBException& e) {
    cerr << "Erreur Gurobi " << e.getErrorCode() << " : " << e.getMessage() << endl;
    return 2;
  } catch (exception& e) {
    cerr << "Erreur : " << e.what() << endl;
    return 3;
  }
  return 0;
}
