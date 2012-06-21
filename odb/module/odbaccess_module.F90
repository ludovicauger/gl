

 MODULE odbaccess_module
#include "tsmbkind.h"

 USE odb_module, only : ODB_SIZEOF_INT

  implicit none

! ODB access variables
! --------------------
 INTEGER_M :: h, rc, npools, poolno, nmypools,old_npools
 INTEGER_M :: jpool, jtypes, jhdr, jbody
 INTEGER_M :: nproc, myproc, pid, maxbufrlen
 character(len=20) :: dbname

 INTEGER_M, allocatable :: mypools(:)
 INTEGER_M, allocatable :: bufr(:,:), tmpbufr(:)
 INTEGER_M, allocatable :: bufrlen(:) ! BUFR message lengths
 INTEGER_M, allocatable :: bufroff(:) ! BUFR message offsets
 REAL_B, allocatable :: hdr(:,:), body(:,:), errstat(:,:), update_1(:,:), update_2(:,:), update_3(:,:)
 REAL_B, allocatable :: reo3(:,:), satob(:,:), sat(:,:), atovs(:,:), atovs_pred(:,:)
 REAL_B, allocatable :: scatt(:,:), scatt_body(:,:)

 INTEGER_M :: nrows_bufr, nrows_hdr, nrows_body, nrows_errstat, nrows_update_1, nrows_update_2, nrows_update_3
 INTEGER_M :: ncols_bufr, ncols_hdr, ncols_body, ncols_errstat, ncols_update_1, ncols_update_2, ncols_update_3
 INTEGER_M :: nrows_reo3, nrows_satob, nrows_sat, nrows_atovs, nrows_atovs_pred, nrows_scatt, nrows_scatt_body
 INTEGER_M :: ncols_reo3, ncols_satob, ncols_sat, ncols_atovs, ncols_atovs_pred, ncols_scatt, ncols_scatt_body
 INTEGER_M :: nra, bufr_offset, jbufr

 INTEGER_M :: nbufrmsgs ! the actual no. of UNIQUE (multisubset) BUFR-messages
 character(len=20), save  :: cvar(3) = (/'$subtype ','$bufrtype','$satinst '/)
 REAL_B :: z(size(cvar))

 INTEGER_M :: subtype, bufrtype, satinst
 INTEGER_M, allocatable :: types(:,:)
 INTEGER_M :: nrows_types, ncols_types

 character(len=20) viewname
 INTEGER_M, parameter :: sizeof_int = ODB_SIZEOF_INT
 
END MODULE odbaccess_module
