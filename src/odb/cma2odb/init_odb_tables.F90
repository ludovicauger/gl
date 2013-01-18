SUBROUTINE init_odb_tables()
USE PARKIND1  , ONLY : JPIM     ,JPRB
USE YOMHOOK   , ONLY : LHOOK,   DR_HOOK
USE YOMVAR   , ONLY : LCLDSINK
USE YOMCOCTP , ONLY : NSSMI, NGTHRB, NGBRAD
USE YOEPHY   , ONLY : LEGBRAD
USE yomdb
USE odb_module
implicit none
INTERFACE
#include "getactivedb.h"
#include "getdb.h"
#include "putdb.h"
END INTERFACE

INTEGER(KIND=JPIM)              :: ihandle, nmypools, jpool, ipoolno, j
INTEGER(KIND=JPIM)              :: iret, iversion
INTEGER(KIND=JPIM)              :: info(4)
REAL(KIND=JPRB)                 :: zinfo(0)
INTEGER(KIND=JPIM), allocatable :: mypools(:)
REAL(KIND=JPRB)                 :: ZHOOK_HANDLE
character(len=1)                :: CLENV
INTEGER(KIND=JPIM)              :: ioffset, ilen, rc, irows, icols, irad, ibody
LOGICAL                         :: LLauxiliary_present, LLtable_present, LLGBRAD, LLSSMI, LLNGTHRB


#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('INIT_ODB_TABLES',0,ZHOOK_HANDLE)

call util_cgetenv('ODB_AUXILIARY_TABLES',' ',CLENV,ilen)
LLauxiliary_present = (CLENV == '1')

ihandle = getactivedb()

!== Pool information

nmypools = ODB_poolinfo(ihandle)
allocate(mypools(nmypools))
nmypools = ODB_poolinfo(ihandle, mypools)

do jpool=1,nmypools  ! each MPI processor owns several pools in the merged ECMA (one per observation group)
   ipoolno = mypools(jpool)



! For codetype=NGTHRB (210)
  iret = 0
  iversion = 1
  CALL GETDB('INIT_TABLES', iversion, iret, info, 0, ZINFO, 0, &
            & -1, -1, ipoolno, -1, NGTHRB, -1)

  LLNGTHRB = (iret > 0)

  do j=1, iret
    ROBHDR(j, MLNK_RADIANCE2RADIANCE_BODY(1)) = ROBSU(j, MLNK_HDR2BODY(1)) ! offset
    ROBHDR(j, MLNK_RADIANCE2RADIANCE_BODY(2)) = ROBSU(j, MLNK_HDR2BODY(2)) ! length

    if (LCLDSINK) THEN
      ROBHDR(j, MLNK_RADIANCE2CLOUD_SINK(1)) = ROBSU(j, MLNK_HDR2SAT(1)) ! offset
      ROBHDR(j, MLNK_RADIANCE2CLOUD_SINK(2)) = ROBSU(j, MLNK_HDR2SAT(2)) ! length
    endif
  enddo
  CALL PUTDB('INIT_TABLES', iversion, iret, info, 0, ZINFO, 0)

! For codetype=NSSMI (215)
  iret = 0
  iversion = 1
  CALL GETDB('INIT_TABLES', iversion, iret, info, 0, ZINFO, 0, &
            & -1, -1, ipoolno, -1, NSSMI, -1)

  LLSSMI = (iret > 0)

  do j=1, iret
    ROBHDR(j, MLNK_RADIANCE2ALLSKY(1)) = ROBSU(j, MLNK_HDR2SAT(1)) ! offset
    ROBHDR(j, MLNK_RADIANCE2ALLSKY(2)) = ROBSU(j, MLNK_HDR2SAT(2)) ! length

    ROBHDR(j, MLNK_RADIANCE2RADIANCE_BODY(1)) = ROBSU(j, MLNK_HDR2BODY(1)) ! offset
    ROBHDR(j, MLNK_RADIANCE2RADIANCE_BODY(2)) = ROBSU(j, MLNK_HDR2BODY(2)) ! length

  enddo

  CALL PUTDB('INIT_TABLES', iversion, iret, info, 0, ZINFO, 0)

!--- Body part i.e. version 2

! we first need to create the header-like tables (cloud_sink, allsky)

  rc = ODB_getsize(ihandle, '@radiance', irad, icols, poolno=ipoolno)

  if (LCLDSINK .and. LLNGTHRB) then
    rc = ODB_remove(ihandle, '@cloud_sink', poolno=ipoolno)
    INFO(1) = irad
    INFO(2) = ipoolno
    CALL GETATDB('@CLOUD_SINK', -1, INFO, 2)
    CALL PUTATDB('@CLOUD_SINK', -1, INFO, 2)
    rc = ODB_pack(ihandle, '@cloud_sink', poolno=ipoolno)
  endif


  if (LLSSMI) then
    rc = ODB_remove(ihandle, '@allsky', poolno=ipoolno)
    INFO(1) = irad
    INFO(2) = ipoolno
    CALL GETATDB('@ALLSKY', -1, INFO, 2)
    CALL PUTATDB('@ALLSKY', -1, INFO, 2)
    rc = ODB_pack(ihandle, '@allsky', poolno=ipoolno)
  endif


! For codetype=NSSMI (215)
  iret = 0
  iversion = 2
  CALL GETDB('INIT_TABLES', iversion, iret, info, 0, ZINFO, 0, &
            & -1, -1, ipoolno, -1, NSSMI, -1)

  do j=1, iret

    ROBODY(j, MLNK_ALLSKY2ALLSKY_BODY(1)) = ROBSU(j, MLNK_HDR2BODY(1)) ! offset
    ROBODY(j, MLNK_ALLSKY2ALLSKY_BODY(2)) = ROBSU(j, MLNK_HDR2BODY(2)) ! length

  enddo

  CALL PUTDB('INIT_TABLES', iversion, iret, info, 0, ZINFO, 0)

!-- Create body-like tables i.e. allsky_body

  rc = ODB_getsize(ihandle, '@body', ibody, icols, poolno=ipoolno)

  if (LLSSMI) then
    rc = ODB_remove(ihandle, '@allsky_body', poolno=ipoolno)
    INFO(1) = ibody
    INFO(2) = ipoolno
    CALL GETATDB('@ALLSKY_BODY', -1, INFO, 2)
    CALL PUTATDB('@ALLSKY_BODY', -1, INFO, 2)
    rc = ODB_pack(ihandle, '@allsky_body', poolno=ipoolno)
  endif

  if (LLSSMI .or. LLNGTHRB) then
    rc = ODB_getsize(ihandle, '@radiance_body', irows, icols, poolno=ipoolno)
    LLtable_present = (irows > 0)
    if (.not. LLtable_present) then
      rc = ODB_remove(ihandle, '@radiance_body', poolno=ipoolno)
      INFO(1) = ibody
      INFO(2) = ipoolno
      CALL GETATDB('@RADIANCE_BODY', -1, INFO, 2)
      CALL PUTATDB('@RADIANCE_BODY', -1, INFO, 2)
      rc = ODB_pack(ihandle, '@radiance_body', poolno=ipoolno)
    endif 
  endif

!-- Create modsurf tables
 iret = 0
 iversion = 1
 CALL GETDB('INIT_MODSURF', iversion, iret, info, 0, ZINFO, 0, &
         & -1, -1, ipoolno, -1, -1, -1)
 irows = iret
 ioffset=0
 do j=1, iret
   ROBSU(j, MLNK_HDR2MODSURF(1)) = ioffset ! offset
   ROBSU(j, MLNK_HDR2MODSURF(2)) = 1 ! length
   ioffset = ioffset + 1
 enddo
 CALL PUTDB('INIT_MODSURF', iversion, iret, info, 0, ZINFO, 0)

 rc = ODB_remove(ihandle, '@modsurf', poolno=ipoolno)
 INFO(1) = irows
 INFO(2) = ipoolno
 CALL GETATDB('@MODSURF', -1, INFO, 2)
 CALL PUTATDB('@MODSURF', -1, INFO, 2)
 rc = ODB_pack(ihandle, '@modsurf', poolno=ipoolno)


! For obstype=NGBRAD (14)
  iret = 0
  iversion = 1
  CALL GETDB('INIT_GBRAD', iversion, iret, info, 0, ZINFO, 0, &
            & -1, -1, ipoolno, -1, -1, -1)
  LLGBRAD = (iret > 0)
!*AF  if (LLGBRAD .and. LEGBRAD) THEN
  if (LLGBRAD) THEN
    irows = iret
    ioffset=0
    do j=1, iret
      ROBSU(j, MLNK_HDR2GBRAD(1)) = ioffset ! offset
      ROBSU(j, MLNK_HDR2GBRAD(2)) = 1 ! length
      ioffset = ioffset + 1
    enddo
    CALL PUTDB('INIT_GBRAD', iversion, iret, info, 0, ZINFO, 0)

    rc = ODB_remove(ihandle, '@gbrad', poolno=ipoolno)
    INFO(1) = irows
    INFO(2) = ipoolno
    CALL GETATDB('@GBRAD', -1, INFO, 2)
    CALL PUTATDB('@GBRAD', -1, INFO, 2)
    rc = ODB_pack(ihandle, '@gbrad', poolno=ipoolno)

! gbrad body part
    iret = 0
    iversion = 2
    CALL GETDB('INIT_GBRAD', iversion, iret, info, 0, ZINFO, 0, &
            & -1, -1, ipoolno, -1, -1, -1)
    do j=1, iret
      ROBSU(j, MLNK_GBRAD2GBRAD_BODY(1)) = ROBSU(j, MLNK_HDR2BODY(1)) ! offset
      ROBSU(j, MLNK_GBRAD2GBRAD_BODY(2)) = ROBSU(j, MLNK_HDR2BODY(2))
    enddo
    CALL PUTDB('INIT_GBRAD', iversion, iret, info, 0, ZINFO, 0)

    rc = ODB_remove(ihandle, '@gbrad_body', poolno=ipoolno)
    INFO(1) = ibody
    INFO(2) = ipoolno
    CALL GETATDB('@GBRAD_BODY', -1, INFO, 2)
    CALL PUTATDB('@GBRAD_BODY', -1, INFO, 2)
    rc = ODB_pack(ihandle, '@gbrad_body', poolno=ipoolno)
  end if


!-- Create auxiliary tables if necessary

  IF (LLauxiliary_present) THEN
    iret = 0
    iversion = 1
    CALL GETDB('INIT_AUXILIARY', iversion, iret, info, 0, ZINFO, 0, &
            & -1, -1, ipoolno, -1, -1, -1)
    irows = iret
    ioffset=0
    do j=1, iret
      ROBSU(j, MLNK_HDR2AUXILIARY(1)) = ioffset ! offset
      ROBSU(j, MLNK_HDR2AUXILIARY(2)) = 1 ! length
      ioffset = ioffset + 1
    enddo
    CALL PUTDB('INIT_AUXILIARY', iversion, iret, info, 0, ZINFO, 0)
    
    rc = ODB_remove(ihandle, '@auxiliary', poolno=ipoolno)
    INFO(1) = irows
    INFO(2) = ipoolno
    CALL GETATDB('@AUXILIARY', -1, INFO, 2)
    CALL PUTATDB('@AUXILIARY', -1, INFO, 2)
    rc = ODB_pack(ihandle, '@auxiliary', poolno=ipoolno)

! Body part
    iret = 0
    iversion = 2
    CALL GETDB('INIT_AUXILIARY', iversion, iret, info, 0, ZINFO, 0, &
            & -1, -1, ipoolno, -1, -1, -1)
    do j=1, iret
      ROBSU(j, MLNK_AUXILIARY2AUXILIARY_BODY(1)) = ROBSU(j, MLNK_HDR2BODY(1)) ! offset
      ROBSU(j, MLNK_AUXILIARY2AUXILIARY_BODY(2)) = ROBSU(j, MLNK_HDR2BODY(2))
    enddo
    CALL PUTDB('INIT_AUXILIARY', iversion, iret, info, 0, ZINFO, 0)

    rc = ODB_remove(ihandle, '@auxiliary_body', poolno=ipoolno)
    INFO(1) = ibody
    INFO(2) = ipoolno
    CALL GETATDB('@AUXILIARY_BODY', -1, INFO, 2)
    CALL PUTATDB('@AUXILIARY_BODY', -1, INFO, 2)
    rc = ODB_pack(ihandle, '@auxiliary_body', poolno=ipoolno)
  ENDIF

enddo


IF (LHOOK) CALL DR_HOOK('INIT_ODB_TABLES',1,ZHOOK_HANDLE)

END SUBROUTINE init_odb_tables

