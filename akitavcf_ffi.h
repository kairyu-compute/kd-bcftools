#ifndef AKITAVCF_FFI_H
#define AKITAVCF_FFI_H

#define AKITAVCF_VERSION "0.1.0rc1"
#define AKITAVCF_FALLBACK_UPSTREAM (-2)

int akitavcf_rust_query_fast(int argc, char *argv[]);
int akitavcf_rust_view_fast(int argc, char *argv[]);

#endif
