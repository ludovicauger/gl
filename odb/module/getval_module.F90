MODULE getval_module
#include "tsmbkind.h"

USE odb_module

 implicit none


 INTEGER_M   :: g_gpheight
 INTEGER_M   :: g_pressure
 INTEGER_M   :: g_tovs_cha
 INTEGER_M   :: g_scat_cha
 INTEGER_M   :: g_dd
 INTEGER_M   :: g_ff
 INTEGER_M   :: g_u
 INTEGER_M   :: g_v
 INTEGER_M   :: g_t
 INTEGER_M   :: g_ps
 INTEGER_M   :: g_z
 INTEGER_M   :: g_vt
 INTEGER_M   :: g_td
 INTEGER_M   :: g_rh
 INTEGER_M   :: g_q
 INTEGER_M   :: g_vs
 INTEGER_M   :: g_ds
 INTEGER_M   :: g_u10m
 INTEGER_M   :: g_v10m
 INTEGER_M   :: g_t2m
 INTEGER_M   :: g_td2m
 INTEGER_M   :: g_rh2m
 INTEGER_M   :: g_rr
 INTEGER_M   :: g_trtr
 INTEGER_M   :: g_sdepth
 INTEGER_M   :: g_sfall
 INTEGER_M   :: g_ptend
 INTEGER_M   :: g_dz
 INTEGER_M   :: g_pwc
 INTEGER_M   :: g_rawbt
 INTEGER_M   :: g_rawra
 INTEGER_M   :: g_cllqw
 INTEGER_M   :: g_scatss
 INTEGER_M   :: g_scatff
 INTEGER_M   :: g_scatdd
 INTEGER_M   :: g_o3lay
 INTEGER_M   :: g_height

contains 

subroutine getval(h)
#include "tsmbkind.h"
 

 implicit none

INTEGER_M, intent(in) :: h

g_gpheight=ODB_getval(h,'$gpheight')
g_pressure=ODB_getval(h,'$pressure')
g_tovs_cha=ODB_getval(h,'$tovs_cha')
g_scat_cha=ODB_getval(h,'$scat_cha')
g_dd=ODB_getval(h,'$dd')
g_ff=ODB_getval(h,'$ff')
g_u=ODB_getval(h,'$u')
g_v=ODB_getval(h,'$v')
g_t=ODB_getval(h,'$t')
g_ps=ODB_getval(h,'$ps')
g_z=ODB_getval(h,'$z')
g_vt=ODB_getval(h,'$vt')
g_td=ODB_getval(h,'$td')
g_rh=ODB_getval(h,'$rh')
g_q=ODB_getval(h,'$q')
g_vs=ODB_getval(h,'$vs')
g_ds=ODB_getval(h,'$ds')
g_u10m=ODB_getval(h,'$u10m')
g_v10m=ODB_getval(h,'$v10m')
g_t2m=ODB_getval(h,'$t2m')
g_td2m=ODB_getval(h,'$td2m')
g_rh2m=ODB_getval(h,'$rh2m')
g_rr=ODB_getval(h,'$rr')
g_trtr=ODB_getval(h,'$trtr')
g_sdepth=ODB_getval(h,'$sdepth')
g_sfall=ODB_getval(h,'$sfall')
g_ptend=ODB_getval(h,'$ptend')
g_dz=ODB_getval(h,'$dz')
g_pwc=ODB_getval(h,'$pwc')
g_rawbt=ODB_getval(h,'$rawbt')
g_rawra=ODB_getval(h,'$rawra')
g_cllqw=ODB_getval(h,'$cllqw')
g_scatss=ODB_getval(h,'$scatss')
g_scatff=ODB_getval(h,'$scatff')
g_scatdd=ODB_getval(h,'$scatdd')
g_o3lay=ODB_getval(h,'$o3lay')
g_height=ODB_getval(h,'$height')


return

end subroutine getval
END MODULE getval_module
