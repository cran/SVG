// Generated automatically by Rcpp - do not edit by hand

#include <R.h>
#include <Rinternals.h>
#include <stdlib.h>
#include <R_ext/Rdynload.h>

/* .Call calls */
extern SEXP _SVG_moranI_cpp(SEXP, SEXP);
extern SEXP _SVG_moranI_full_cpp(SEXP, SEXP);
extern SEXP _SVG_binarize_kmeans_cpp(SEXP, SEXP);
extern SEXP _SVG_dist_matrix_cpp(SEXP);
extern SEXP _SVG_knn_adj_cpp(SEXP, SEXP);
extern SEXP _SVG_fisher_spatial_cpp(SEXP, SEXP, SEXP);

static const R_CallMethodDef CallEntries[] = {
    {"_SVG_moranI_cpp", (DL_FUNC) &_SVG_moranI_cpp, 2},
    {"_SVG_moranI_full_cpp", (DL_FUNC) &_SVG_moranI_full_cpp, 2},
    {"_SVG_binarize_kmeans_cpp", (DL_FUNC) &_SVG_binarize_kmeans_cpp, 2},
    {"_SVG_dist_matrix_cpp", (DL_FUNC) &_SVG_dist_matrix_cpp, 1},
    {"_SVG_knn_adj_cpp", (DL_FUNC) &_SVG_knn_adj_cpp, 2},
    {"_SVG_fisher_spatial_cpp", (DL_FUNC) &_SVG_fisher_spatial_cpp, 3},
    {NULL, NULL, 0}
};

void R_init_SVG(DllInfo *dll) {
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
