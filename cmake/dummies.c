#include <stdio.h>
#include <stdlib.h>
static void msg(const char *routine)
{
  fprintf(stderr,"Error: Should not be calling the dummy routine '%s'\n", routine);
#ifndef NO_ABORT
  abort();
  exit(1);
#endif
}

void e02bcf_() { msg("e02bcf_"); }
void iclosefdb_() { msg("iclosefdb_"); }
void iflushfdb_() { msg("iflushfdb_"); }
void iinitfdb_() { msg("iinitfdb_"); }
void iinitfdb_vpp_() { msg("iinitfdb_vpp_"); }
void incdate_() { msg("incdate_"); }
void iopenfdb_() { msg("iopenfdb_"); }
void ireadfdb_() { msg("ireadfdb_"); }
void isetcommfdb_() { msg("isetcommfdb_"); }
void iset_fdb_root_() { msg("iset_fdb_root_"); }
void isetfieldcountfdb_() { msg("isetfieldcountfdb_"); }
void isetrankfdb_() { msg("isetrankfdb_"); }
void isetvalfdb_() { msg("isetvalfdb_"); }
void iwritefdb_() { msg("iwritefdb_"); }
void rdpxfa_() { msg("rdpxfa_"); }
void svipc_open_() { msg("svipc_open_"); }
void svipc_read_() { msg("svipc_read_"); }
void svipc_write_() { msg("svipc_write_"); }
void vacos_() { msg("vacos_"); }
void vasin_() { msg("vasin_"); }
void vdiv_() { msg("vdiv_"); }
void vexp_() { msg("vexp_"); }
void vlog_() { msg("vlog_"); }
void vrec_() { msg("vrec_"); }
void imultio_notify_step_() { msg("vrec_"); }
void imultio_write_() { msg("vrec_"); }
void imultio_flush_() { msg("vrec_"); }
