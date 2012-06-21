MODULE YOMDBAUX
! Auxiliary and internal stuff for database hiding layer
#include "tsmbkind.h"

USE YOMDB, ONLY : MDIDB
IMPLICIT NONE
SAVE
PUBLIC
INTEGER_M, PRIVATE :: i
INTEGER_M, PARAMETER :: JPMAXSIMVIEWS = 16
!***  Observational array lengths
INTEGER_M :: NROWS_ROBHDR = 0
INTEGER_M :: NCOLS_ROBHDR = 0
INTEGER_M :: NROWS_SATSLEV = 0
INTEGER_M :: NCOLS_SATSLEV = 0
INTEGER_M :: NROWS_SATPRED = 0
INTEGER_M :: NCOLS_SATPRED = 0
INTEGER_M :: NROWS_SATBODY = 0
INTEGER_M :: NCOLS_SATBODY = 0
INTEGER_M :: NROWS_SATHDR = 0
INTEGER_M :: NCOLS_SATHDR = 0
INTEGER_M :: NROWS_MOBODY = 0
INTEGER_M :: NCOLS_MOBODY = 0
INTEGER_M :: NROWS_MOBHDR = 0
INTEGER_M :: NCOLS_MOBHDR = 0
INTEGER_M :: NROWS_SATMLEV = 0
INTEGER_M :: NCOLS_SATMLEV = 0
INTEGER_M :: NROWS_ROBODY = 0
INTEGER_M :: NCOLS_ROBODY = 0
INTEGER_M :: NROWS_MOBSU = 0
INTEGER_M :: NCOLS_MOBSU = 0
INTEGER_M :: NROWS_ROBSU = 0
INTEGER_M :: NCOLS_ROBSU = 0
INTEGER_M :: NROWS_ROBDDR = 0
INTEGER_M :: NCOLS_ROBDDR = 0
!***  For caching
INTEGER_M :: MCURPO = 0      ! Current offset to ROBHDR/MOBHDR
INTEGER_M, ALLOCATABLE :: MCACHE(:) ! Prefetched set numbers for each set
INTEGER_M :: NCACHELEN = 0   ! Will be set to NMXLEN by default
INTEGER_M :: NCACHESET = 1   ! How many ROBHDR/MOBHDR sets are cached in >= 1
!*** Disable UNMAPDB-function
LOGICAL :: LUNMAPDB_DO = .TRUE.
!*** Non-IFS/ARPEGE related dynamic MDB-pointers
!*** PREODB, BUFRBASE and PRESCREEN specific
INTEGER_M, PARAMETER :: JP_MAXDESC = 10
INTEGER_M, PARAMETER :: JP_MAXDUPL = 16
INTEGER_M :: MDB_source_AT_desc   = MDIDB
INTEGER_M :: MDB_version_AT_desc  = MDIDB
INTEGER_M :: MDB_acl_AT_desc      = MDIDB
INTEGER_M :: MDB_creadate_AT_desc = MDIDB
INTEGER_M :: MDB_creatime_AT_desc = MDIDB
INTEGER_M :: MDB_creaby_AT_desc   = MDIDB
INTEGER_M :: MDB_moddate_AT_desc  = MDIDB
INTEGER_M :: MDB_modtime_AT_desc  = MDIDB
INTEGER_M :: MDB_modby_AT_desc    = MDIDB
INTEGER_M :: MDB_fulldesc_AT_desc(JP_MAXDESC) = (/(MDIDB, i=1,JP_MAXDESC)/)
INTEGER_M :: MLNK_desc2hdr(2) = (/(MDIDB, i=1,2)/)
INTEGER_M :: MLNK_hdr2bufr(2) = (/(MDIDB, i=1,2)/)
INTEGER_M :: MDB_subclass_AT_hdr = MDIDB
INTEGER_M :: MDB_rdbtype_AT_hdr  = MDIDB
INTEGER_M :: MDB_subtype_AT_hdr  = MDIDB
INTEGER_M :: MDB_bufrtype_AT_hdr = MDIDB
INTEGER_M :: MDB_flag_AT_hdr     = MDIDB
INTEGER_M :: MDB_numlev_AT_hdr   = MDIDB
INTEGER_M :: MDB_duplseqno_AT_hdr(JP_MAXDUPL) = (/(MDIDB, i=1,JP_MAXDUPL)/)
INTEGER_M :: MDB_msg_AT_bufr     = MDIDB
INTEGER_M :: MDB_thinbox_AT_hdr  = MDIDB
INTEGER_M :: MDB_msec_AT_hdr     = MDIDB
INTEGER_M :: MDB_satid_AT_hdr    = MDIDB
INTEGER_M :: MDB_orbit_AT_hdr    = MDIDB
INTEGER_M :: MDB_fov_AT_hdr      = MDIDB
INTEGER_M :: MDB_scanline_AT_hdr = MDIDB
INTEGER_M :: MDB_zenith_AT_hdr   = MDIDB
!*** End of PREODB, BUFRBASE and PRESCREEN specific
CONTAINS
SUBROUTINE YOMDBAUX_DUMMY_SUB
!-- This is enforce linker (on SGI at least) to complain about 
!   unsatisfied references if module was not present in libifs.a.
!   We namely have seen cases, where SGI linker happily
!   creates executables, without knowing about "yomdbaux.o".
!   This is possible, since "YOMDBAUX.mod" was available at the time
!   of compilation!
!   This routine should be removed when the ODB/IFS migration is over.
END SUBROUTINE YOMDBAUX_DUMMY_SUB
END MODULE YOMDBAUX
