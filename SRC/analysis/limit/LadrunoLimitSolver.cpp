// LADRUNO-HEADER-START
// ==========================================================================
//
//   ▄█          ▄████████ ████████▄     ▄████████ ███    █▄  ███▄▄▄▄    ▄██████▄
//  ███         ███    ███ ███   ▀███   ███    ███ ███    ███ ███▀▀▀██▄ ███    ███
//  ███         ███    ███ ███    ███   ███    ███ ███    ███ ███   ███ ███    ███
//  ███         ███    ███ ███    ███  ▄███▄▄▄▄██▀ ███    ███ ███   ███ ███    ███
//  ███       ▀███████████ ███    ███ ▀▀███▀▀▀▀▀   ███    ███ ███   ███ ███    ███
//  ███         ███    ███ ███    ███ ▀███████████ ███    ███ ███   ███ ███    ███
//  ███▌    ▄   ███    ███ ███   ▄███   ███    ███ ███    ███ ███   ███ ███    ███
//  █████▄▄██   ███    █▀  ████████▀    ███    ███ ████████▀   ▀█   █▀   ▀██████▀
//  ▀                                   ███    ███
//
//  Ladruno — a research fork of OpenSees
//  Created by:  Nicolas Mora Bowen  ·  Patricio Palacios  ·  José Abell  ·  Guppi
//
// Header auto-stamped by Ladruno_scripts/stamp_headers.py (art: banner_ASCII.txt).
// Do not hand-edit between the markers; edit the script/art and re-run instead.
// ==========================================================================
// LADRUNO-HEADER-END

// Authors: Nicolas Mora Bowen, Guppi (Ladruno)
// Created: 01/2027
//
// LadrunoLimitSolver -- see the header. Numbers in parentheses are sections of 237f_solve_steps.md.

#include "LadrunoLimitSolver.h"

#include "LadrunoLimitLower.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <filesystem>
#include <limits>
#include <thread>
#include <memory>

#ifdef _WIN32
#  ifndef NOMINMAX
#    define NOMINMAX
#  endif
#  include <windows.h>
#else
#  include <dlfcn.h>
#endif

namespace ladruno_limit {

namespace {

const char *const ADAPTER_VARIABLE = "LADRUNO_LIMIT_ADAPTER";
#ifdef _WIN32
const char *const ADAPTER_FILE = "ladruno_limit_adapter.dll";
#else
const char *const ADAPTER_FILE = "ladruno_limit_adapter.so";
#endif

// --- the library ----------------------------------------------------------------------------------------------------

#ifdef _WIN32
std::string environment(const char *name)
{
  const std::wstring key(name, name + std::strlen(name));
  const DWORD n = GetEnvironmentVariableW(key.c_str(), NULL, 0);   // the process's own table, not a C library's copy of it
  if (n == 0) return std::string();
  std::wstring value(n, L'\0');
  value.resize(GetEnvironmentVariableW(key.c_str(), &value[0], n));
  return std::filesystem::path(value).u8string();
}

std::filesystem::path ownFolder()
{
  HMODULE module = NULL;
  if (!GetModuleHandleExW(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS | GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT,
                          reinterpret_cast<LPCWSTR>(&ownFolder), &module))
    return std::filesystem::path();
  std::wstring name(32768, L'\0');
  name.resize(GetModuleFileNameW(module, &name[0], (DWORD)name.size()));
  return std::filesystem::path(name).parent_path();
}

typedef HMODULE Library;

// The full path, so that the adapter's own libraries are looked for beside it.
Library openLibrary(const std::filesystem::path &path, std::string &error)
{
  const UINT mode = SetErrorMode(SEM_FAILCRITICALERRORS);   // no message box
  const Library library = LoadLibraryExW(path.c_str(), NULL, LOAD_WITH_ALTERED_SEARCH_PATH);
  if (library == NULL) error = "Windows error " + std::to_string(GetLastError());
  SetErrorMode(mode);
  return library;
}

void *symbol(Library library, const char *name) { return reinterpret_cast<void *>(GetProcAddress(library, name)); }
void closeLibrary(Library library) { FreeLibrary(library); }
#else
std::string environment(const char *name)
{
  const char *value = std::getenv(name);
  return value ? value : "";
}

std::filesystem::path ownFolder()
{
  Dl_info info;
  if (dladdr(reinterpret_cast<void *>(&ownFolder), &info) == 0 || info.dli_fname == NULL) return std::filesystem::path();
  std::error_code ignored;
  return std::filesystem::absolute(info.dli_fname, ignored).parent_path();
}

typedef void *Library;

Library openLibrary(const std::filesystem::path &path, std::string &error)
{
  const Library library = dlopen(path.c_str(), RTLD_NOW | RTLD_LOCAL);
  if (library == NULL) {
    const char *text = dlerror();
    error = text ? text : "no reason given";
  }
  return library;
}

void *symbol(Library library, const char *name) { return dlsym(library, name); }
void closeLibrary(Library library) { dlclose(library); }
#endif

// A text of the adapter, for a record and a message: one line of printable ASCII.
std::string clean(const char *text, std::size_t most)
{
  std::string out;
  for (std::size_t i = 0; text && i < most && text[i] != '\0'; i++)
    out += text[i] >= 0x20 && text[i] < 0x7f ? text[i] : '?';
  return out;
}

bool offers(const ladruno_limit_adapter &adapter, const std::string &name)
{
  return ("," + clean(adapter.linear_solvers, 1000) + ",").find("," + name + ",") != std::string::npos;
}

// --- settings (3.2), by the names of Clarabel -------------------------------------------------------------------------

struct Setting {
  std::string name;
  i64 kind;
  double real;
  i64 integer;
  std::string text;
};

class Settings
{
public:
  void real(const char *name, double v) { put({name, LADRUNO_LIMIT_SETTING_REAL, v, 0, ""}); }
  void integer(const char *name, i64 v) { put({name, LADRUNO_LIMIT_SETTING_INTEGER, 0.0, v, ""}); }
  void boolean(const char *name, bool v) { put({name, LADRUNO_LIMIT_SETTING_BOOLEAN, 0.0, v ? 1 : 0, ""}); }
  void text(const char *name, const std::string &v) { put({name, LADRUNO_LIMIT_SETTING_TEXT, 0.0, 0, v}); }

  std::vector<ladruno_limit_setting> list() const
  {
    std::vector<ladruno_limit_setting> out;
    for (const Setting &s : items)
      out.push_back({s.name.c_str(), s.kind, s.real, s.integer, s.kind == LADRUNO_LIMIT_SETTING_TEXT ? s.text.c_str() : NULL});
    return out;
  }

  Json json() const
  {
    Json out = Json::object();
    for (const Setting &s : items)
      out[s.name] = s.kind == LADRUNO_LIMIT_SETTING_REAL      ? Json(s.real)
                    : s.kind == LADRUNO_LIMIT_SETTING_INTEGER ? Json(s.integer)
                    : s.kind == LADRUNO_LIMIT_SETTING_BOOLEAN ? Json(s.integer != 0)
                                                              : Json(s.text);
    return out;
  }

private:
  void put(const Setting &setting)
  {
    for (Setting &s : items)
      if (s.name == setting.name) {
        s = setting;
        return;
      }
    items.push_back(setting);
  }
  std::vector<Setting> items;
};

const i64 MAX_ITER = 200;
const i64 E_SMALL = 1500;   // below it a repeated solve costs little (4.4)
const i64 E_LARGE = 5000;   // above it a field that a solver called solved is kept, whatever the tests say (3.5)
const double ACCURACY = 1e-4;        // `acc`
const double GAP_LIMIT = 1e-3, EQUALITY_LIMIT = 1e-8, YIELD_LIMIT = 1e-7;   // 4.5

void none(Settings &) {}

// The tolerances of Clarabel 0.11.1 when nobody names them. For the record only: they are not sent.
void defaults(Settings &s)
{
  s.real("tol_gap_abs", 1e-8);
  s.real("tol_gap_rel", 1e-8);
  s.real("tol_feas", 1e-8);
  s.real("reduced_tol_gap_abs", 5e-5);
  s.real("reduced_tol_gap_rel", 5e-5);
  s.real("reduced_tol_feas", 1e-4);
}

void eps(Settings &s)
{
  s.real("static_regularization_constant", 5e-8);
  s.real("tol_gap_abs", 1e-5);
  s.real("tol_gap_rel", 1e-5);
  s.real("tol_feas", 1e-6);
  s.real("reduced_tol_gap_abs", 1e-3);
  s.real("reduced_tol_gap_rel", 1e-3);
}

void patient(Settings &s)
{
  s.real("static_regularization_constant", 5e-8);
  s.integer("iterative_refinement_max_iter", 60);
  s.real("iterative_refinement_stop_ratio", 1.2);
}

struct Attempt {
  const char *name;
  void (*preset)(Settings &);
  double regularization;     // 0 keeps the preset's
  bool otherLinearSolver;    // the other built-in one
  double reducedGap;         // 0 keeps the preset's. It is then also the limit on the gap
};

std::vector<Attempt> attemptsOf(const Problem &problem, const Formulation &formulation)
{
  if (formulation.kind != FormulationKind::Lower)
    return {{"patient", patient, 0.0, false, 0.0}, {"patient", patient, 0.0, true, 0.0}, {"patient", patient, 1e-7, false, 0.0}};
  std::vector<Attempt> list;
  if (problem.numTets() <= E_SMALL) list.push_back({"default", none, 0.0, false, 0.0});
  list.push_back({"eps", eps, 0.0, false, 0.0});
  list.push_back({"eps", eps, 1e-7, false, 0.0});
  list.push_back({"eps", eps, 0.0, true, 0.0});
  list.push_back({"eps", eps, 0.0, false, 2e-2});
  return list;
}

// --- statuses (3.4) -------------------------------------------------------------------------------------------------

struct Verdict {
  const char *status;
  const char *reason;   // NULL with a field
};

Verdict verdictOf(const ladruno_limit_solution &said, double timeLimit, const std::vector<double> &x)
{
  const bool outOfTime = timeLimit > 0.0 && !(said.solve_time < timeLimit);
  switch (said.status) {
  case LADRUNO_LIMIT_STATUS_SOLVED:
  case LADRUNO_LIMIT_STATUS_ALMOST_SOLVED:
    if (!std::all_of(x.begin(), x.end(), [](double v) { return std::isfinite(v); }))
      return {"numerical_error", "the solution holds a number that is not finite"};
    if (said.status == LADRUNO_LIMIT_STATUS_SOLVED) return {"solved", NULL};
    // The solver says "almost" also of the last iterate of a run that a limit ended. Contract 15.3: no number from that.
    if (outOfTime) return {"time_limit", "the time limit ended the run"};
    if (said.iterations >= MAX_ITER) return {"iteration_limit", "the iteration limit ended the run"};
    return {"almost_solved", NULL};
  case LADRUNO_LIMIT_STATUS_PRIMAL_INFEASIBLE:
    return {"primal_infeasible", "the solver reports that this mesh has no field that meets the conditions; nothing has proved it"};
  case LADRUNO_LIMIT_STATUS_DUAL_INFEASIBLE:
    return {"dual_infeasible", "the solver reports that the value has no limit on this mesh; nothing has proved it"};
  case LADRUNO_LIMIT_STATUS_ITERATION_LIMIT: return {"iteration_limit", "the iteration limit ended the run"};
  case LADRUNO_LIMIT_STATUS_TIME_LIMIT: return {"time_limit", "the time limit ended the run"};
  default: return {"numerical_error", "the solver stopped without an answer"};
  }
}

class Clock
{
public:
  Clock() : start(std::chrono::steady_clock::now()) {}
  double seconds() const { return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count(); }

private:
  std::chrono::steady_clock::time_point start;
};

// d_unit of a support query (2): the size of its direction.
double directionUnit(const Problem &problem, const Query &query)
{
  double unit = 0.0;
  for (const Six &d : query.direction)
    for (int c = 0; c < 6; c++) unit = std::max(unit, std::fabs(d[c]) * (c < 3 ? 1.0 : problem.lengthScale));
  return unit;
}

// JSON has no number for these.
Json number(double v) { return std::isfinite(v) ? Json(v) : Json(); }

// One solve after the other through one adapter, within one time limit.
class Session
{
public:
  struct Answer {
    std::string status, reason;   // reason: empty with a field
    std::string statusText;
    std::vector<double> x, z;
    ladruno_limit_solution said;
    double wallTime = 0.0;
    Json step, tolerances;
    bool hasField() const { return reason.empty(); }
  };

  Session(const Problem &problem, const ladruno_limit_adapter &a, const SolveOptions &o, bool indefinite)
      : adapter(a), options(o), noPivots(indefinite)
  {
    linear = !o.linearSolver.empty() ? o.linearSolver : offers(a, "mkl") ? "mkl" : "faer";
    // More threads do not pay on small programs, and on a busy computer they cost a lot.
    threads = o.threads > 0 ? o.threads
              : problem.numTets() <= E_SMALL ? 1 : std::max(1, std::min(4, (int)std::thread::hardware_concurrency()));
    if (o.threads > 0 && linear == "mkl")
      throw std::runtime_error("-threads is for the built-in linear solvers. Set MKL_NUM_THREADS for mkl, or ask for -linearSolver faer");
  }

  const std::string &linearSolver() const { return linear; }
  bool outOfTime() const { return options.timeLimit > 0.0 && clock.seconds() >= options.timeLimit; }

  // The linear solver of an attempt, empty when the adapter lacks it.
  std::string methodOf(const Attempt &attempt) const
  {
    if (!attempt.otherLinearSolver) return linear;
    const std::string other = linear == "faer" ? "qdldl" : "faer";
    return offers(adapter, other) ? other : std::string();
  }

  Answer run(const ConicProgram &program, const Attempt &attempt, const char *purpose, bool wantDual) const
  {
    Answer out;
    const std::string method = methodOf(attempt);
    Settings settings, named, tolerances;
    defaults(tolerances);
    for (Settings *s : {&tolerances, &named}) {
      attempt.preset(*s);
      if (attempt.reducedGap > 0.0) {
        s->real("reduced_tol_gap_abs", attempt.reducedGap);
        s->real("reduced_tol_gap_rel", attempt.reducedGap);
      }
    }
    if (attempt.regularization > 0.0) named.real("static_regularization_constant", attempt.regularization);
    if (method == "mkl") {
      named.integer("max_threads", 0);   // a positive number returns non-finite numbers in Clarabel 0.11.1 (3.1)
      if (noPivots) {
        named.integer("pardiso_iparm[9]", 8);
        named.integer("pardiso_iparm[20]", 0);
      }
    } else {
      named.integer("max_threads", threads);
    }
    settings = named;
    settings.boolean("verbose", false);
    settings.integer("max_iter", MAX_ITER);
    settings.text("direct_solve_method", method);
    const double left = options.timeLimit > 0.0 ? std::max(options.timeLimit - clock.seconds(), 1e-3) : 0.0;
    if (left > 0.0) settings.real("time_limit", left);

    std::vector<ladruno_limit_cone> cones = {{LADRUNO_LIMIT_CONE_ZERO, program.nZero, 1}};
    for (const ConeBlock &block : program.cones)
      if (block.count > 0) cones.push_back({LADRUNO_LIMIT_CONE_SOC, block.dim, block.count});
    if (program.nonnegative > 0) cones.push_back({LADRUNO_LIMIT_CONE_NONNEGATIVE, program.nonnegative, 1});
    const ladruno_limit_program sent = {program.nVariables, program.nRows, program.indptr.data(), program.indices.data(),
                                        program.data.data(), program.b.data(), program.c.data(), NULL, NULL, NULL,
                                        (i64)cones.size(), cones.data()};
    const double unknown = std::numeric_limits<double>::quiet_NaN();
    out.x.assign((std::size_t)program.nVariables, unknown);
    if (wantDual) out.z.assign((std::size_t)program.nRows, unknown);
    ladruno_limit_solution &said = out.said;
    said = ladruno_limit_solution();
    said.x = out.x.data();
    said.z = wantDual ? out.z.data() : NULL;
    const std::vector<ladruno_limit_setting> list = settings.list();
    const Clock solveClock;
    const int answer = adapter.solve(&sent, list.data(), (i64)list.size(), &said);
    out.wallTime = solveClock.seconds();

    if (answer == LADRUNO_LIMIT_NO_LINEAR_SOLVER) {
      out.status = "not_run";
      out.reason = "the adapter has no linear solver '" + method + "' on this computer; it has: " + clean(adapter.linear_solvers, 200);
      return out;
    }
    require(answer == LADRUNO_LIMIT_OK, "adapter_failed",
            (answer == LADRUNO_LIMIT_BAD_SETTING ? "the adapter refuses a setting: " : "the adapter failed: ") +
                clean(said.message, sizeof(said.message)));

    const Verdict verdict = verdictOf(said, left, out.x);
    out.status = verdict.status;
    out.reason = verdict.reason ? verdict.reason : "";
    out.statusText = clean(said.status_text, sizeof(said.status_text));
    if (!std::all_of(out.z.begin(), out.z.end(), [](double v) { return std::isfinite(v); })) out.z.clear();

    out.tolerances = tolerances.json();
    out.step = Json::object();
    out.step["purpose"] = purpose;
    out.step["preset"] = attempt.name;
    out.step["status_raw"] = out.statusText;
    out.step["iterations"] = said.iterations;
    out.step["wall_time_s"] = out.wallTime;
    out.step["direct_solve_method"] = method;
    out.step["linear_solver"] = clean(said.linear_solver, sizeof(said.linear_solver));
    out.step["linear_solver_threads"] = said.linear_solver_threads;
    out.step["overrides"] = named.json();
    return out;
  }

private:
  const ladruno_limit_adapter &adapter;
  const SolveOptions &options;
  const bool noPivots;   // PARDISO without its 2x2 pivots: Uppers with friction (3.1)
  const Clock clock;
  std::string linear;
  int threads = 1;
};

Json jsonOf(const LowerTests &tests, double gapLimit)
{
  Json out = Json::object();
  out["gap_rel"] = number(tests.gapRel);
  out["gap_rel_limit"] = gapLimit;
  out["gap_est"] = number(tests.gapEst);
  out["r_eq"] = number(tests.rEq);
  out["r_cone"] = number(tests.rCone);
  out["acc"] = ACCURACY;
  return out;
}

// The interior field of a Lower by its clearance program (4.6). `program` is the scaled program of the main solve and is
// changed. Whatever happens here, the main result stays.
void findInterior(const Problem &problem, const Query &query, const LowerSolve &lower, const LowerTests &tests, const Session &session,
                  const std::vector<Attempt> &attempts, ConicProgram &program, Solution &out, Json &steps)
{
  Json &record = out.settings["interior"];
  out.interiorReason = "no solve of it gave a field";
  if (!lower.hasStress()) {
    out.interiorReason = "the problem has neither strength nor fixed loads, so the program for it has no scale, and none was solved";
    record["refused"] = out.interiorReason;
    return;
  }
  InteriorField best;
  try {
    lower.toClearance(program);
    for (const Attempt &attempt : attempts) {
      if (session.methodOf(attempt).empty()) continue;
      if (session.outOfTime()) {
        if (best.clearance == Clearance::Refused) out.interiorReason = "the time limit ended the run before it";
        break;
      }
      Session::Answer answer = session.run(program, attempt, "interior field", false);
      if (answer.status == "not_run") break;
      Json &step = answer.step;
      if (!answer.hasField()) {
        steps.push(step);
        if (best.clearance == Clearance::Refused) out.interiorReason = answer.reason;
        if (answer.status != "numerical_error" && answer.status != "iteration_limit") break;
        continue;
      }
      const double clearance = answer.x.back();   // in units of stress, which are about the strength
      answer.x.pop_back();
      Candidate inside;
      std::vector<double> x = answer.x;
      lower.restore(x);
      candidateOf(problem, query, *program.formulation, x, inside);
      answer.x.push_back(clearance);
      const LowerTests own = lower.test(program, answer.x, {}, 0.0, 0.0, inside);
      step["clearance"] = clearance * lower.stressUnit();
      step["r_eq"] = number(own.rEq);
      if (inside.claims && own.rEq <= EQUALITY_LIMIT) {
        InteriorField field = lower.interiorOf(out.field, tests, inside, own.sRef);
        step["g_int"] = number(field.largestYield);
        if (field.clearance != Clearance::Refused && (best.clearance == Clearance::Refused || field.largestYield < best.largestYield))
          best = std::move(field);
      }
      steps.push(step);
      if (best.clearance == Clearance::Sure) break;
      if (best.clearance == Clearance::Weak && problem.numTets() > E_LARGE) break;   // another attempt costs hours
      if (best.clearance == Clearance::Refused)
        out.interiorReason = !(own.rEq <= EQUALITY_LIMIT) ? "the field that was found does not meet the equilibrium rows"
                             : clearance <= 1e-6 ? "every stress field of this mesh that meets the loads touches the yield surface somewhere. "
                                                   "No Lower of this problem on this mesh can be certified"
                                                 : "the field that was found is too close to the yield surface";
      if (clearance <= 1e-6) break;
    }
  } catch (const std::exception &error) {   // the adapter or the memory: a field that was found stays
    if (best.clearance == Clearance::Refused) out.interiorReason = error.what();
  }
  if (best.clearance == Clearance::Refused) {
    record["refused"] = out.interiorReason;
    return;
  }
  record["source"] = "clearance program";
  record["form"] = best.averaged ? "mean with the solution" : "as solved";
  record["g_int"] = best.largestYield;
  record["mu_est"] = number(best.repairEstimate);
  record["sure"] = best.clearance == Clearance::Sure;
  out.hasInterior = true;
  out.interiorReason.clear();
  out.interiorSigma.swap(best.sigma);
  out.interiorValue = best.value;
}

}  // namespace

const ladruno_limit_adapter &loadAdapter(const std::string &asked, std::string &loadedFrom)
{
  std::filesystem::path path;
  std::string given = asked, source = "-adapter";
  if (given.empty()) {
    given = environment(ADAPTER_VARIABLE);
    source = ADAPTER_VARIABLE;
  }
  std::error_code ignored;
  if (!given.empty()) {
    path = std::filesystem::absolute(std::filesystem::u8path(given), ignored);
    require(std::filesystem::is_regular_file(path, ignored), "no_adapter", "there is no file '" + given + "' (" + source + ")");
  } else {
    const std::filesystem::path folder = ownFolder();
    path = folder / ADAPTER_FILE;
    require(!folder.empty() && std::filesystem::is_regular_file(path, ignored), "no_adapter",
            std::string("OpenSees has no conic solver of its own. Put a solver adapter named ") + ADAPTER_FILE + " into '" +
                folder.u8string() + "', or name one with -adapter <file> or with the variable " + ADAPTER_VARIABLE +
                ". `limitAnalysis export` works without one");
  }
  loadedFrom = path.u8string();

  std::string error;
  const Library library = openLibrary(path, error);
  require(library != NULL, "adapter_load", "'" + loadedFrom + "' cannot be loaded: " + error);
  const auto abi = reinterpret_cast<ladruno_limit_adapter_abi_function>(symbol(library, "ladruno_limit_adapter_abi"));
  const auto get = reinterpret_cast<ladruno_limit_adapter_get_function>(symbol(library, "ladruno_limit_adapter_get"));
  if (abi == NULL || get == NULL) {
    closeLibrary(library);
    throw Refusal("adapter_load", "'" + loadedFrom + "' is a library, but not a solver adapter of limitAnalysis");
  }
  const int version = abi();
  if (version != LADRUNO_LIMIT_ABI) {
    closeLibrary(library);
    throw Refusal("adapter_version", "'" + loadedFrom + "' speaks version " + std::to_string(version) +
                                         " of the adapter interface, and this OpenSees speaks version " +
                                         std::to_string(LADRUNO_LIMIT_ABI));
  }
  const ladruno_limit_adapter *adapter = get();
  if (adapter == NULL || adapter->solve == NULL || clean(adapter->solver_name, 100).empty()) {
    closeLibrary(library);
    throw Refusal("adapter_load", "'" + loadedFrom + "' gives no solver");
  }
  return *adapter;
}

void solve(const Problem &problem, const Query &query, ConicProgram &program, const ladruno_limit_adapter &adapter,
           const SolveOptions &options, Solution &out)
{
  out = Solution();
  const Formulation &formulation = *program.formulation;
  const bool upper = formulation.kind != FormulationKind::Lower;
  bool friction = false;
  for (i64 e = 0; e < problem.numTets(); e++) friction = friction || problem.regions[problem.elementRegion[e]].alpha > 0.0;
  const Session session(problem, adapter, options, upper && friction);

  Json &record = out.settings;
  record = Json::object();
  record["form"] = "the program of contract 15.4";
  record["direct_solve_method"] = session.linearSolver();
  record["time_limit"] = options.timeLimit > 0.0 ? Json(options.timeLimit) : Json();
  record["max_iter"] = MAX_ITER;
  record["adapter"]["name"] = clean(adapter.name, 100);
  record["adapter"]["version"] = clean(adapter.version, 100);

  // The solver's own copy. An Upper's problem is homogeneous in d, and with a tiny d the absolute tolerances would be large (2).
  const double unit = upper && query.isSupport() ? directionUnit(problem, query) : 1.0;
  std::unique_ptr<LowerSolve> lower;
  if (!upper) {
    lower.reset(new LowerSolve(problem, query));
    lower->scale(program);
    record["form"] = "the program of contract 15.4 in units of its own, with its equality rows divided";
    record["units"]["s_unit"] = lower->stressUnit();
    record["units"][query.isSupport() ? "value_unit" : "l_unit"] = lower->valueUnit();
  } else if (unit != 1.0) {
    record["units"]["d_unit"] = unit;
    for (i64 i = 0; i < program.nZero; i++) program.b[i] /= unit;
  }

  const std::vector<Attempt> attempts = attemptsOf(problem, formulation);
  Json steps = Json::list();
  LowerTests tests;                // of the field that is kept
  const Attempt *kept = NULL;      // the attempt that gave it
  bool keptPasses = false, last = false;
  std::string unconfirmed;         // an infeasibility that one solve of a Lower reported

  // What the record says about the main solve: the attempt whose field is kept, or the last one.
  const auto report = [&](const Session::Answer &answer) {
    out.status = answer.status;
    out.statusText = answer.statusText;
    out.reason = answer.reason;
    out.iterations = answer.said.iterations;
    out.wallTime = answer.wallTime;
    for (const char *key : {"status_raw", "iterations", "direct_solve_method", "linear_solver", "linear_solver_threads", "overrides"})
      record[key] = Json(answer.step)[key];
    record["tolerances"] = answer.tolerances;
  };

  for (const Attempt &attempt : attempts) {
    if (session.methodOf(attempt).empty()) continue;
    if (session.outOfTime()) {   // the clock is read before every solve (3.5)
      if (!kept) {
        out.reason = out.solved ? "the time limit ended the run before another attempt" : "no time was left for a solve";
        out.status = out.solved ? "time_limit" : "not_run";
      }
      break;
    }
    Session::Answer answer;
    try {
      answer = session.run(program, attempt, "main solve", !upper);
    } catch (const std::exception &error) {
      if (!kept) throw;
      Json step = Json::object();   // a further attempt never costs the field of an earlier one
      step["purpose"] = "main solve";
      step["preset"] = attempt.name;
      step["failed"] = error.what();
      steps.push(step);
      break;
    }
    if (answer.status == "not_run") {   // no setting changes that
      if (!kept) {
        out.status = answer.status;
        out.reason = answer.reason;
      }
      break;
    }
    out.solved = true;

    Candidate field;
    if (answer.hasField()) {
      std::vector<double> x = answer.x;
      if (lower) lower->restore(x);
      else
        for (double &v : x) v *= unit;
      candidateOf(problem, query, formulation, x, field);
      if (!field.claims) {
        answer.status = "numerical_error";
        answer.reason = field.referenceWork <= 0.0 && upper
                            ? "the velocity field does no positive work on the reference load, so it bounds nothing"
                            : "the value of the field is not a finite number";
      }
    }
    if (answer.hasField()) {
      LowerTests found;
      bool passes = true;
      if (lower) {
        const double gapLimit = attempt.reducedGap > 0.0 ? attempt.reducedGap : GAP_LIMIT;
        found = lower->test(program, answer.x, answer.z, answer.said.primal_objective, answer.said.dual_objective, field);
        passes = found.gapRel <= gapLimit && found.rEq <= EQUALITY_LIMIT && found.rCone <= YIELD_LIMIT;
        answer.step["tests"] = jsonOf(found, gapLimit);
      }
      steps.push(answer.step);
      // Of the fields that pass, the higher Lower. Without one, the field that meets the rows best: only the checker can refuse it.
      if (!kept || (passes && !keptPasses) || (passes && field.value > out.field.value) ||
          (!passes && !keptPasses && found.rEq < tests.rEq)) {
        report(answer);
        out.field = std::move(field);
        tests = found;
        kept = &attempt;
        keptPasses = passes;
      }
      if (last || (!passes && problem.numTets() > E_LARGE && answer.status == "solved")) break;
      if (!passes) continue;
      // The dual shows how far the value may lie below the optimum. Without a dual there is nothing to compare.
      if (!(found.gapEst > ACCURACY) || problem.numTets() > E_SMALL) break;
      last = true;
      continue;
    }

    steps.push(answer.step);
    if (!kept) report(answer);
    if (last) break;
    // An infeasibility is an answer, but a Lower asks a second time, with other settings (3.5). For an Upper the same
    // program with the same settings would say the same again. Another attempt changes nothing about a time limit.
    const bool infeasible = answer.status == "primal_infeasible" || answer.status == "dual_infeasible";
    if (infeasible && lower && answer.status != unconfirmed) {
      unconfirmed = answer.status;
      continue;
    }
    if (answer.status != "numerical_error" && answer.status != "iteration_limit") break;
  }

  if (kept && lower) {
    record["tests"] = jsonOf(tests, kept->reducedGap > 0.0 ? kept->reducedGap : GAP_LIMIT);
    record["tests"]["passed"] = keptPasses;
    out.needsInterior = lower->needsInterior();
    if (out.needsInterior) {
      std::vector<Attempt> order = {*kept};   // the settings that solved the main program first
      for (const Attempt &attempt : attempts)
        if (&attempt != kept) order.push_back(attempt);
      findInterior(problem, query, *lower, tests, session, order, program, out, steps);
    }
  }
  record["steps"] = steps;
}

}  // namespace ladruno_limit
