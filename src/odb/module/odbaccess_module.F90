 MODULE odbaccess_module
USE PARKIND1  ,ONLY : JPIM     ,JPRD

 USE odb_module, only : ODB_SIZEOF_INT

  implicit none

! ODB access variables
! --------------------
 INTEGER(KIND=JPIM) :: h, rc, npools, poolno, nmypools,old_npools
 INTEGER(KIND=JPIM) :: jpool, jtypes, jhdr, jbody
 INTEGER(KIND=JPIM) :: nproc, myproc, pid, maxbufrlen
 character(len=20) :: dbname

 INTEGER(KIND=JPIM), allocatable :: mypools(:)
 INTEGER(KIND=JPIM), allocatable :: bufr(:,:), tmpbufr(:)
 INTEGER(KIND=JPIM), allocatable :: bufrlen(:) ! BUFR message lengths
 INTEGER(KIND=JPIM), allocatable :: bufroff(:) ! BUFR message offsets
! REAL(KIND=JPRD), allocatable :: hdr(:,:), body(:,:), errstat(:,:), update_1(:,:), update_2(:,:), update_3(:,:)
 REAL(KIND=JPRD), allocatable :: hdr(:,:), body(:,:), errstat(:,:), update(:,:,:)
 REAL(KIND=JPRD), allocatable :: resat(:,:), satob(:,:), sat(:,:), atovs(:,:), atovs_pred(:,:)
 REAL(KIND=JPRD), allocatable :: scatt(:,:), scatt_body(:,:)

! INTEGER(KIND=JPIM) :: nrows_bufr, nrows_hdr, nrows_body, nrows_errstat, nrows_update_1, nrows_update_2, nrows_update_3
 INTEGER(KIND=JPIM) :: nrows_bufr, nrows_hdr, nrows_body, nrows_errstat
 INTEGER(KIND=JPIM), allocatable :: nrows_update(:)
 INTEGER(KIND=JPIM) :: ncols_bufr, ncols_hdr, ncols_body, ncols_errstat, ncols_update_1, ncols_update_2, ncols_update_3
! INTEGER(KIND=JPIM) :: ncols_bufr, ncols_hdr, ncols_body, ncols_errstat
 INTEGER(KIND=JPIM), allocatable :: ncols_update(:)
 INTEGER(KIND=JPIM) :: nrows_resat, nrows_satob, nrows_sat, nrows_atovs, nrows_atovs_pred, nrows_scatt, nrows_scatt_body
 INTEGER(KIND=JPIM) :: ncols_resat, ncols_satob, ncols_sat, ncols_atovs, ncols_atovs_pred, ncols_scatt, ncols_scatt_body
 INTEGER(KIND=JPIM) :: nra, bufr_offset, jbufr

 INTEGER(KIND=JPIM) :: nbufrmsgs ! the actual no. of UNIQUE (multisubset) BUFR-messages
 character(len=20), save  :: cvar(3) = (/'$subtype ','$bufrtype','$satinst '/)
 REAL(KIND=JPRD) :: z(size(cvar))

 INTEGER(KIND=JPIM) :: subtype, bufrtype, satinst
 INTEGER(KIND=JPIM), allocatable :: types(:,:)
 INTEGER(KIND=JPIM) :: nrows_types, ncols_types

 character(len=20) viewname
 INTEGER(KIND=JPIM), parameter :: sizeof_int = ODB_SIZEOF_INT
 
END MODULE odbaccess_module
