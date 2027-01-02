/* A solver adapter of limitAnalysis that solves nothing (WP-237f part 2): it gives back what a test wrote down. The
 * tests compile it. Everything it does comes from text files whose names are in environment variables:
 *
 *   LADRUNO_FAKE_ANSWER   one block per call, in order; the last one serves every further call:
 *                           <return value> <status number> <status text> <iterations> <solve_time> <file of x or ->
 *                         the file of x holds n_variables doubles, little-endian. It may go on with n_rows doubles of the
 *                         dual and the two objectives
 *   LADRUNO_FAKE_LOG      every call is appended: the sizes, the cones and the settings as they arrived
 *
 * Compile with -DFAKE_ABI=<n> for another interface version, and with -DFAKE_NO_GET for a library that is no adapter.
 */

#include "LadrunoLimitAdapter.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#  include <windows.h>
#  define EXPORT __declspec(dllexport)
#else
#  define EXPORT __attribute__((visibility("default")))
#endif

#ifndef FAKE_ABI
#  define FAKE_ABI LADRUNO_LIMIT_ABI
#endif

static int calls = 0;
static char last_answer[1024] = "";

static int variable(const char *name, char *out, int size)
{
#ifdef _WIN32
  const int n = (int)GetEnvironmentVariableA(name, out, (DWORD)size);   /* what Python set after this program started */
  return n > 0 && n < size;
#else
  const char *value = getenv(name);
  if (value == NULL || (int)strlen(value) >= size) return 0;
  strcpy(out, value);
  return 1;
#endif
}

static int32_t failed(ladruno_limit_solution *out, const char *why)
{
  snprintf(out->message, sizeof(out->message), "fake adapter: %s", why);
  return LADRUNO_LIMIT_FAILED;
}

static int32_t fake_solve(const ladruno_limit_program *p, const ladruno_limit_setting *settings, int64_t n_settings,
                          ladruno_limit_solution *out)
{
  char path[1024], x_path[1024], text[64];
  int answer, status, i;
  long long iterations;
  double solve_time;
  FILE *file;

  if (variable("LADRUNO_FAKE_LOG", path, sizeof(path)) && (file = fopen(path, "a")) != NULL) {
    fprintf(file, "program %lld %lld\n", (long long)p->n_variables, (long long)p->n_rows);
    for (i = 0; i < p->n_cones; i++)
      fprintf(file, "cone %lld %lld %lld\n", (long long)p->cones[i].kind, (long long)p->cones[i].dim, (long long)p->cones[i].count);
    for (i = 0; i < n_settings; i++) {
      const ladruno_limit_setting *s = &settings[i];
      if (s->kind == LADRUNO_LIMIT_SETTING_REAL) fprintf(file, "setting %s real %.17g\n", s->name, s->real);
      else if (s->kind == LADRUNO_LIMIT_SETTING_TEXT) fprintf(file, "setting %s text %s\n", s->name, s->text);
      else fprintf(file, "setting %s %s %lld\n", s->name, s->kind == LADRUNO_LIMIT_SETTING_BOOLEAN ? "boolean" : "integer",
                   (long long)s->integer);
    }
    fclose(file);
  }

  if (!variable("LADRUNO_FAKE_ANSWER", path, sizeof(path))) return failed(out, "LADRUNO_FAKE_ANSWER is not set");
  if (strcmp(path, last_answer) != 0) {   /* another test */
    strcpy(last_answer, path);
    calls = 0;
  }
  calls++;
  if ((file = fopen(path, "r")) == NULL) return failed(out, "no answer file");
  for (i = 0; i < calls; i++) {
    int a, s;
    long long n;
    double t;
    char word[64], name[1024];
    if (fscanf(file, "%d %d %63s %lld %lf %1023[^\n]", &a, &s, word, &n, &t, name) != 6) break;
    answer = a; status = s; iterations = n; solve_time = t;
    strcpy(text, word);
    strcpy(x_path, name);
  }
  fclose(file);
  if (i == 0) return failed(out, "the answer file is empty");

  out->status = status;
  out->iterations = iterations;
  out->solve_time = solve_time;
  out->linear_solver_threads = 1;
  strcpy(out->status_text, text);
  strcpy(out->linear_solver, "fake");
  if (answer != LADRUNO_LIMIT_OK) {
    snprintf(out->message, sizeof(out->message), "told to answer %d", answer);
    return answer;
  }
  if (strcmp(x_path, "-") != 0) {
    size_t read;
    if ((file = fopen(x_path, "rb")) == NULL) return failed(out, "no file of x");
    read = fread(out->x, sizeof(double), (size_t)p->n_variables, file);
    if (read == (size_t)p->n_variables && (i = fgetc(file)) != EOF) {
      double objectives[2];
      ungetc(i, file);
      if (out->z == NULL) return failed(out, "nobody asked for the dual");
      read = fread(out->z, sizeof(double), (size_t)p->n_rows, file) == (size_t)p->n_rows && fread(objectives, sizeof(double), 2, file) == 2
                 ? read : 0;
      out->primal_objective = objectives[0];
      out->dual_objective = objectives[1];
    }
    if (read != (size_t)p->n_variables || fgetc(file) != EOF) {
      fclose(file);
      return failed(out, "the file of x has another length");
    }
    fclose(file);
  }
  return LADRUNO_LIMIT_OK;
}

static const ladruno_limit_adapter ADAPTER = {"fake", "1", "fake-solver", "0.0", "faer,qdldl", fake_solve};

EXPORT int32_t ladruno_limit_adapter_abi(void) { return FAKE_ABI; }
#ifndef FAKE_NO_GET
EXPORT const ladruno_limit_adapter *ladruno_limit_adapter_get(void) { return &ADAPTER; }
#else
EXPORT const void *nothing(void) { return &ADAPTER; }
#endif
