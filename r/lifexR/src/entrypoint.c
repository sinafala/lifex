/* R calls R_init_lifexR when it loads the package.  It registers extendr's panic hook, which keeps
 * Rust's panic report out of the console (an error from lifex reaches R as an R error with the
 * same message; EXTENDR_BACKTRACE=true shows Rust's report), and forwards to the routine
 * registration that extendr generates in the Rust static library, which also keeps the linker
 * from dropping it. */
void register_extendr_panic_hook(void);
void R_init_lifexR_extendr(void *dll);

void R_init_lifexR(void *dll) {
    register_extendr_panic_hook();
    R_init_lifexR_extendr(dll);
}
