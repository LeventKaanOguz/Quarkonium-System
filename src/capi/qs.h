/* C interface of the QuarkStructures engine (libqs). Every language reaches the
 * engine through these calls; none of them holds logic of its own. The request
 * and result objects are documented in docs/API.md. Strings are UTF-8, units
 * are GeV and GeV^-1. Calls are safe from several threads. */
#ifndef QS_H
#define QS_H

#ifdef __cplusplus
extern "C" {
#endif

#if defined(_WIN32)
#define QS_API __declspec(dllexport)
#else
#define QS_API __attribute__((visibility("default")))
#endif

/* Version of the engine, e.g. "1.5.0". Owned by the library. */
QS_API const char* qs_version(void);

/* Run a request (JSON object) and return the result (JSON object). The result
 * has "ok": true and "result", or "ok": false and "error". The string belongs
 * to the caller: release it with qs_free. NULL only if memory is exhausted. */
QS_API char* qs_run(const char* request_json);
QS_API void qs_free(char* result);

/* Message of the last failed typed call of this thread ("" if none). Owned by
 * the library, valid until the next typed call of the thread. */
QS_API const char* qs_last_error(void);

/* Typed calls. `model_json` is the "model" object of a request; flavours are
 * 'u', 'd', 's', 'c', 'b'. They return NaN (or -1) on failure. */

/* Quark-antiquark potential of a colour singlet at r (GeV^-1) for the total
 * spin S (0 or 1), GeV. */
QS_API double qs_potential(const char* model_json, char quark, char antiquark,
                           int S, double r);

/* Mass (GeV) of the level n (0 = lowest) of the quark-antiquark partial wave
 * (L, S) with J = L + S. */
QS_API double qs_meson_mass(const char* model_json, char quark, char antiquark,
                            int L, int S, int n);

/* Solve a "system" request and write at most `capacity` level masses (GeV).
 * Returns the number written. */
QS_API int qs_system_masses(const char* request_json, double* masses,
                            int capacity);

#ifdef __cplusplus
}
#endif
#endif /* QS_H */
