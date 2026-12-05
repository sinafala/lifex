/* R calls R_init_lifexR when it loads the package; it forwards to the routine registration that
 * extendr generates in the Rust static library, which also keeps the linker from dropping it. */
void R_init_lifexR_extendr(void *dll);

void R_init_lifexR(void *dll) {
    R_init_lifexR_extendr(dll);
}
