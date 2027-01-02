/* Authors: Nicolas Mora Bowen, Guppi (Ladruno)
 * Created: 01/2027
 *
 * LadrunoLimitAdapter.h -- the interface between the limit-analysis engine and a conic solver (WP-237f part 2, ADR 237
 * D6). An adapter is a shared library that the engine loads at run time. The fork links no conic solver.
 *
 * Plain C, without OpenSees and without the C library beyond <stdint.h>: an adapter copies this file as it is. It may be
 * written in any language that can export two C functions:
 *
 *   int32_t                         ladruno_limit_adapter_abi(void);   returns LADRUNO_LIMIT_ABI
 *   const ladruno_limit_adapter    *ladruno_limit_adapter_get(void);   a constant record, valid for ever
 *
 * The engine calls the first one and goes no further if the number is not its own. Any change of a struct, of a number
 * or of a meaning in this file is a new LADRUNO_LIMIT_ABI.
 *
 * The problem is
 *
 *   minimise (1/2) x^T P x + c^T x     subject to     A x + s = b,     s in the product of the cones, in their order
 *
 * Rules for an adapter:
 *   - It reads the program and the settings only during the call, never changes them, and scales its own copy.
 *   - Every buffer belongs to the engine. No memory changes hands.
 *   - No exception and no panic leaves a function.
 *   - It prints nothing.
 *   - A setting that it does not know, or a value that it cannot use, is an error (return LADRUNO_LIMIT_BAD_SETTING) and
 *     never ignored. A setting that is not in the list keeps the solver's default.
 *   - It reports what the solver said. What a status means for a result is the engine's business.
 */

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

#ifndef LadrunoLimitAdapter_h
#define LadrunoLimitAdapter_h

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define LADRUNO_LIMIT_ABI 1

/* Kinds of cones. For SOC the first entry of s is the head: s_0 >= |(s_1, ..., s_(dim-1))|. */
#define LADRUNO_LIMIT_CONE_ZERO 0
#define LADRUNO_LIMIT_CONE_NONNEGATIVE 1
#define LADRUNO_LIMIT_CONE_SOC 2

typedef struct {
  int64_t kind;
  int64_t dim;     /* rows of one cone */
  int64_t count;   /* so many cones of this kind and size, one after the other */
} ladruno_limit_cone;

/* Sparse matrices by columns, indices from 0. Row indices increase within a column. */
typedef struct {
  int64_t n_variables;
  int64_t n_rows;
  const int64_t *A_indptr;    /* n_variables + 1 */
  const int64_t *A_indices;
  const double *A_data;
  const double *b;            /* n_rows */
  const double *c;            /* n_variables */
  const int64_t *P_indptr;    /* the upper triangle of P with its diagonal; all three are NULL when P is zero */
  const int64_t *P_indices;
  const double *P_data;
  int64_t n_cones;            /* entries of `cones`; their rows add up to n_rows */
  const ladruno_limit_cone *cones;
} ladruno_limit_program;

/* Settings carry the solver's own names. `kind` says which value counts. One entry of a list is a setting of its own,
 * with the index in brackets: pardiso_iparm[20]. */
#define LADRUNO_LIMIT_SETTING_REAL 0
#define LADRUNO_LIMIT_SETTING_INTEGER 1
#define LADRUNO_LIMIT_SETTING_BOOLEAN 2   /* in `integer`: 0 or 1 */
#define LADRUNO_LIMIT_SETTING_TEXT 3

typedef struct {
  const char *name;
  int64_t kind;
  double real;
  int64_t integer;
  const char *text;   /* UTF-8, NULL for the other kinds */
} ladruno_limit_setting;

/* What the solver said. An end that is none of these is OTHER; `status_text` always has the solver's own word. */
#define LADRUNO_LIMIT_STATUS_OTHER 0
#define LADRUNO_LIMIT_STATUS_SOLVED 1
#define LADRUNO_LIMIT_STATUS_ALMOST_SOLVED 2
#define LADRUNO_LIMIT_STATUS_PRIMAL_INFEASIBLE 3
#define LADRUNO_LIMIT_STATUS_DUAL_INFEASIBLE 4
#define LADRUNO_LIMIT_STATUS_ALMOST_PRIMAL_INFEASIBLE 5
#define LADRUNO_LIMIT_STATUS_ALMOST_DUAL_INFEASIBLE 6
#define LADRUNO_LIMIT_STATUS_ITERATION_LIMIT 7
#define LADRUNO_LIMIT_STATUS_TIME_LIMIT 8
#define LADRUNO_LIMIT_STATUS_NUMERICAL_ERROR 9

/* The engine fills the three pointers and sets the rest to zero; the adapter fills the rest. Texts are UTF-8 and end
 * with a zero byte inside their array. */
typedef struct {
  double *x;                      /* n_variables */
  double *z;                      /* n_rows, the dual, or NULL when the engine does not need it */
  double *s;                      /* n_rows, the slacks, or NULL */
  int64_t status;
  int64_t iterations;
  double solve_time;              /* seconds, as the solver counts them against its own time limit */
  double primal_objective;
  double dual_objective;
  int64_t linear_solver_threads;  /* 0 when unknown */
  char status_text[64];
  char linear_solver[64];         /* the one that ran */
  char message[512];              /* why the return value is not LADRUNO_LIMIT_OK */
} ladruno_limit_solution;

/* What `solve` returns. Only after OK does the engine read the rest of the solution. */
#define LADRUNO_LIMIT_OK 0
#define LADRUNO_LIMIT_BAD_SETTING 1
#define LADRUNO_LIMIT_NO_LINEAR_SOLVER 2   /* the linear solver that was asked for is not on this computer */
#define LADRUNO_LIMIT_FAILED 3

typedef struct {
  const char *name, *version;                 /* of the adapter */
  const char *solver_name, *solver_version;   /* of the conic solver: "clarabel", "0.11.1" */
  const char *linear_solvers;                 /* what works on this computer, names between commas: "faer,qdldl,mkl" */
  int32_t (*solve)(const ladruno_limit_program *program, const ladruno_limit_setting *settings, int64_t n_settings,
                   ladruno_limit_solution *solution);
} ladruno_limit_adapter;

typedef int32_t (*ladruno_limit_adapter_abi_function)(void);
typedef const ladruno_limit_adapter *(*ladruno_limit_adapter_get_function)(void);

#ifdef __cplusplus
}
#endif

#endif
