SUBROUTINE INIT_ODB_TABLES(YDDIMV)
USE YOMDIMV, ONLY :  TDIMV
USE PARKIND1 , ONLY : JPIM, JPRB, JPRD
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMVAR   , ONLY : LCLDSINK, LMONITOR_OBSTATFC
USE YOMCOCTP , ONLY : NSSMI, NGTHRB, NGBRAD, NDWLPCD, NLIDAR, NRAINGG
USE YOEPHY   , ONLY : YREPHY
USE YOMVAR   , ONLY : LAEOLUSAMD
USE YOMDB
USE ODB_MODULE
IMPLICIT NONE
#include "getactivedb.h"
#include "getdb.h"
#include "putdb.h"
#include "append_num.h"

TYPE(TDIMV), INTENT(IN)         :: YDDIMV
INTEGER(KIND=JPIM)              :: IHANDLE, NMYPOOLS, JPOOL, IPOOLNO, J, JUP
INTEGER(KIND=JPIM)              :: IRET, IVERSION
INTEGER(KIND=JPIM)              :: INFO(4)
REAL(KIND=JPRB)                 :: ZINFO(0)
INTEGER(KIND=JPIM), ALLOCATABLE :: MYPOOLS(:)
REAL(KIND=JPRB)                 :: ZHOOK_HANDLE
CHARACTER(LEN=1)                :: CLAUX
CHARACTER(LEN=20)               :: CLENV
INTEGER(KIND=JPIM)              :: ISIZE, IOFFSET, ILEN, RC, IROWS, ICOLS, IRAD, IAEOLUS_HDR, IHDR, IBODY, IMXUPD, IDESC
LOGICAL                         :: LLAUXILIARY_PRESENT, LLTABLE_PRESENT, LLGBRAD, LLSSMI, LLNGTHRB, LLRAINGG
CHARACTER(LEN=64)               :: CLTBLNAME
INTEGER(KIND=JPIM)              :: NMXFCDIAG, IFCDIAG
REAL(KIND=JPRD), ALLOCATABLE    :: BODY_LINKS(:,:)
CHARACTER(LEN=64)               :: COLNAME(2)
INTEGER(KIND=JPIM)              :: COLIDX(2), IDX_LEN_BODY, IDX_OFFSET_BODY
INTEGER                         :: NLEV


#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('INIT_ODB_TABLES',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG, &
 & LEGBRAD=>YREPHY%LEGBRAD, LERAINGG=>YREPHY%LERAINGG)

CALL UTIL_CGETENV('ODB_AUXILIARY_TABLES',' ',CLAUX,ILEN)
LLAUXILIARY_PRESENT = (CLAUX == '1')

IHANDLE = GETACTIVEDB()

!== Pool information

NMYPOOLS = ODB_POOLINFO(IHANDLE)
ALLOCATE(MYPOOLS(NMYPOOLS))
NMYPOOLS = ODB_POOLINFO(IHANDLE, MYPOOLS)

DO JPOOL=1,NMYPOOLS  ! each MPI processor owns several pools in the merged ECMA (one per observation group)
   IPOOLNO = MYPOOLS(JPOOL)


! For Aeolus
  IF (.NOT.LAEOLUSAMD) THEN
! Only need the aeolus_l2c table to be added

! We update aeolus_hdr links
    IRET = 0
    IVERSION=3
    CALL GETDB('INIT_TABLES', IVERSION, IAEOLUS_HDR, INFO, 0, ZINFO, 0, &
            & -1, -1, IPOOLNO, -1, -1, -1)
    IF (IAEOLUS_HDR>0) THEN
! We assume we have aeolus_hdr and we just update the links
      IOFFSET=0
      DO J=1, IAEOLUS_HDR
        ROBHDR(J, MLNK_AEOLUS_HDR2AEOLUS_L2C(1)) = IOFFSET ! offset
        ROBHDR(J, MLNK_AEOLUS_HDR2AEOLUS_L2C(2)) =  1 ! length
        IOFFSET = IOFFSET +  1 
      ENDDO
      CALL PUTDB('INIT_TABLES', IVERSION, IRET, INFO, 0, ZINFO, 0)
     
! we create aeolus_l2c table (aeolus_hdr-like table)
      RC = ODB_GETSIZE(IHANDLE, '@aeolus_l2c', IROWS, ICOLS, POOLNO=IPOOLNO)
      IF (IROWS <= 0) THEN
        RC = ODB_REMOVE(IHANDLE, '@aeolus_l2c', POOLNO=IPOOLNO)
        INFO(1) = IAEOLUS_HDR
        INFO(2) = IPOOLNO
        CALL GETATDB('@AEOLUS_L2C', -1, INFO, 2)
        CALL PUTATDB('@AEOLUS_L2C', -1,INFO,2)
      ENDIF
    ENDIF
  ELSE
! Only need the aeolus_auxmet table to be added
    IRET = 0
    IVERSION=3
    CALL GETDB('INIT_TABLES', IVERSION, IAEOLUS_HDR, INFO, 0, ZINFO, 0, &
            & -1, -1, IPOOLNO, -1, -1, -1)
    IF (IAEOLUS_HDR>0) THEN
! We assume we have aeolus_hdr and we just update the links
      IOFFSET=0
      DO J=1, IAEOLUS_HDR
        ROBHDR(J, MLNK_AEOLUS_HDR2AEOLUS_AUXMET(1)) = IOFFSET ! offset
        ROBHDR(J, MLNK_AEOLUS_HDR2AEOLUS_AUXMET(2)) = NFLEVG + 1 ! length
        IOFFSET = IOFFSET + NFLEVG + 1 ! + 1 for the surface
      ENDDO
      CALL PUTDB('INIT_TABLES', IVERSION, IRET, INFO, 0, ZINFO, 0)

! We create aeolus_auxmet table to be filled later
      RC = ODB_GETSIZE(IHANDLE, '@aeolus_auxmet', IROWS, ICOLS, POOLNO=IPOOLNO)
      IF (IROWS <= 0) THEN
        RC = ODB_REMOVE(IHANDLE, '@aeolus_auxmet', POOLNO=IPOOLNO)
        INFO(1) = (NFLEVG + 1)*IAEOLUS_HDR
        INFO(2) = IPOOLNO
        CALL GETATDB('@AEOLUS_AUXMET', -1, INFO, 2)
! Fill in the lev@aeolus_auxmet value
        NLEV=1
        DO J=1, (NFLEVG + 1)*IAEOLUS_HDR
          IF (NLEV > (NFLEVG + 1)) NLEV=1
          !if surface level
          IF (NLEV == (NFLEVG + 1)) THEN 
            SATHDR(J,MDB_LEV_AT_AEOLUS_AUXMET) = 0
          ELSE
            SATHDR(J,MDB_LEV_AT_AEOLUS_AUXMET) = NLEV
          ENDIF
          NLEV=NLEV+1
        ENDDO
        CALL PUTATDB('@AEOLUS_AUXMET', -1, INFO, 2)
        RC = ODB_PACK(IHANDLE, '@aeolus_auxmet', POOLNO=IPOOLNO)
      ENDIF
    ENDIF
  ENDIF
  

! For codetype=NGTHRB (210)
  IRET = 0
  IVERSION = 1
  CALL GETDB('INIT_TABLES', IVERSION, IRET, INFO, 0, ZINFO, 0, &
            & -1, -1, IPOOLNO, -1, NGTHRB, -1)

  LLNGTHRB = (IRET > 0)

  DO J=1, IRET
    ROBHDR(J, MLNK_RADIANCE2RADIANCE_BODY(1)) = ROBSU(J, MLNK_HDR2BODY(1)) ! offset
    ROBHDR(J, MLNK_RADIANCE2RADIANCE_BODY(2)) = ROBSU(J, MLNK_HDR2BODY(2)) ! length

    IF (LCLDSINK) THEN
      ROBHDR(J, MLNK_RADIANCE2CLOUD_SINK(1)) = ROBSU(J, MLNK_HDR2SAT(1)) ! offset
      ROBHDR(J, MLNK_RADIANCE2CLOUD_SINK(2)) = ROBSU(J, MLNK_HDR2SAT(2)) ! length
    ENDIF
  ENDDO
  CALL PUTDB('INIT_TABLES', IVERSION, IRET, INFO, 0, ZINFO, 0)

! For codetype=NSSMI (215)
  IRET = 0
  IVERSION = 1
  CALL GETDB('INIT_TABLES', IVERSION, IRET, INFO, 0, ZINFO, 0, &
            & -1, -1, IPOOLNO, -1, NSSMI, -1)

  LLSSMI = (IRET > 0)

  DO J=1, IRET
    ROBHDR(J, MLNK_RADIANCE2ALLSKY(1)) = ROBSU(J, MLNK_HDR2SAT(1)) ! offset
    ROBHDR(J, MLNK_RADIANCE2ALLSKY(2)) = ROBSU(J, MLNK_HDR2SAT(2)) ! length

    ROBHDR(J, MLNK_RADIANCE2RADIANCE_BODY(1)) = ROBSU(J, MLNK_HDR2BODY(1)) ! offset
    ROBHDR(J, MLNK_RADIANCE2RADIANCE_BODY(2)) = ROBSU(J, MLNK_HDR2BODY(2)) ! length

  ENDDO

  CALL PUTDB('INIT_TABLES', IVERSION, IRET, INFO, 0, ZINFO, 0)

!--- Body part i.e. version 2

! we first need to create the header-like tables (cloud_sink, allsky)

  RC = ODB_GETSIZE(IHANDLE, '@radiance', IRAD, ICOLS, POOLNO=IPOOLNO)
  RC = ODB_GETSIZE(IHANDLE, '@cloud_sink', ISIZE, ICOLS, POOLNO=IPOOLNO)

  IF (LCLDSINK .AND. LLNGTHRB .AND. ISIZE <=0 ) THEN
    RC = ODB_REMOVE(IHANDLE, '@cloud_sink', POOLNO=IPOOLNO)
    INFO(1) = IRAD
    INFO(2) = IPOOLNO
    CALL GETATDB('@CLOUD_SINK', -1, INFO, 2)
    CALL PUTATDB('@CLOUD_SINK', -1, INFO, 2)
    RC = ODB_PACK(IHANDLE, '@cloud_sink', POOLNO=IPOOLNO)
  ENDIF
 

  RC = ODB_GETSIZE(IHANDLE, '@allsky', ISIZE, ICOLS, POOLNO=IPOOLNO)


  IF (LLSSMI .AND. ISIZE <=0 ) THEN
    RC = ODB_REMOVE(IHANDLE, '@allsky', POOLNO=IPOOLNO)
    INFO(1) = IRAD
    INFO(2) = IPOOLNO
    CALL GETATDB('@ALLSKY', -1, INFO, 2)
    CALL PUTATDB('@ALLSKY', -1, INFO, 2)
    RC = ODB_PACK(IHANDLE, '@allsky', POOLNO=IPOOLNO)
  ENDIF


! For codetype=NSSMI (215)
  IRET = 0
  IVERSION = 2
  CALL GETDB('INIT_TABLES', IVERSION, IRET, INFO, 0, ZINFO, 0, &
            & -1, -1, IPOOLNO, -1, NSSMI, -1)

  DO J=1, IRET

    ROBODY(J, MLNK_ALLSKY2ALLSKY_BODY(1)) = ROBSU(J, MLNK_HDR2BODY(1)) ! offset
    ROBODY(J, MLNK_ALLSKY2ALLSKY_BODY(2)) = ROBSU(J, MLNK_HDR2BODY(2)) ! length

  ENDDO

  CALL PUTDB('INIT_TABLES', IVERSION, IRET, INFO, 0, ZINFO, 0)

!-- Create body-like tables i.e. allsky_body

  RC = ODB_GETSIZE(IHANDLE, '@body', IBODY, ICOLS, POOLNO=IPOOLNO)
  RC = ODB_GETSIZE(IHANDLE, '@allsky_body', ISIZE, ICOLS, POOLNO=IPOOLNO)

  IF (LLSSMI .AND. ISIZE <=0 ) THEN
    RC = ODB_REMOVE(IHANDLE, '@allsky_body', POOLNO=IPOOLNO)
    INFO(1) = IBODY
    INFO(2) = IPOOLNO
    CALL GETATDB('@ALLSKY_BODY', -1, INFO, 2)
    CALL PUTATDB('@ALLSKY_BODY', -1, INFO, 2)
    RC = ODB_PACK(IHANDLE, '@allsky_body', POOLNO=IPOOLNO)
  ENDIF

  IF (LLSSMI .OR. LLNGTHRB) THEN
    RC = ODB_GETSIZE(IHANDLE, '@radiance_body', IROWS, ICOLS, POOLNO=IPOOLNO)
    LLTABLE_PRESENT = (IROWS > 0)
    IF (.NOT. LLTABLE_PRESENT) THEN
      RC = ODB_REMOVE(IHANDLE, '@radiance_body', POOLNO=IPOOLNO)
      INFO(1) = IBODY
      INFO(2) = IPOOLNO
      CALL GETATDB('@RADIANCE_BODY', -1, INFO, 2)
      CALL PUTATDB('@RADIANCE_BODY', -1, INFO, 2)
      RC = ODB_PACK(IHANDLE, '@radiance_body', POOLNO=IPOOLNO)
    ENDIF 
  ENDIF

!-- Create modsurf tables
 IRET = 0
 IVERSION = 1
 CALL GETDB('INIT_MODSURF', IVERSION, IRET, INFO, 0, ZINFO, 0, &
         & -1, -1, IPOOLNO, -1, -1, -1)
 IROWS = IRET
 IOFFSET=0
 DO J=1, IRET
   ROBSU(J, MLNK_HDR2MODSURF(1)) = IOFFSET ! offset
   ROBSU(J, MLNK_HDR2MODSURF(2)) = 1 ! length
   IOFFSET = IOFFSET + 1
 ENDDO
 CALL PUTDB('INIT_MODSURF', IVERSION, IRET, INFO, 0, ZINFO, 0)

 RC = ODB_REMOVE(IHANDLE, '@modsurf', POOLNO=IPOOLNO)
 INFO(1) = IROWS
 INFO(2) = IPOOLNO
 CALL GETATDB('@MODSURF', -1, INFO, 2)
 CALL PUTATDB('@MODSURF', -1, INFO, 2)
 RC = ODB_PACK(IHANDLE, '@modsurf', POOLNO=IPOOLNO)


! For obstype=NGBRAD (14)
  IRET = 0
  IVERSION = 1
  RC = ODB_GETSIZE(IHANDLE, '@gbrad', ISIZE, ICOLS, POOLNO=IPOOLNO)
  CALL GETDB('INIT_GBRAD', IVERSION, IRET, INFO, 0, ZINFO, 0, &
            & -1, -1, IPOOLNO, -1, -1, -1)
  LLGBRAD = (IRET > 0)
  IF (LLGBRAD) THEN
    IROWS = IRET
    IOFFSET=0
    DO J=1, IRET
      ROBSU(J, MLNK_HDR2GBRAD(1)) = IOFFSET ! offset
      ROBSU(J, MLNK_HDR2GBRAD(2)) = 1 ! length
      IOFFSET = IOFFSET + 1
    ENDDO
    CALL PUTDB('INIT_GBRAD', IVERSION, IRET, INFO, 0, ZINFO, 0)

    IF (ISIZE <=0) THEN

      RC = ODB_REMOVE(IHANDLE, '@gbrad', POOLNO=IPOOLNO)
      INFO(1) = IROWS
      INFO(2) = IPOOLNO
      CALL GETATDB('@GBRAD', -1, INFO, 2)
      CALL PUTATDB('@GBRAD', -1, INFO, 2)
      RC = ODB_PACK(IHANDLE, '@gbrad', POOLNO=IPOOLNO)
    ENDIF

! gbrad body part
    IRET = 0
    IVERSION = 2
    CALL GETDB('INIT_GBRAD', IVERSION, IRET, INFO, 0, ZINFO, 0, &
            & -1, -1, IPOOLNO, -1, -1, -1)
    DO J=1, IRET
      ROBSU(J, MLNK_GBRAD2GBRAD_BODY(1)) = ROBSU(J, MLNK_HDR2BODY(1)) ! offset
      ROBSU(J, MLNK_GBRAD2GBRAD_BODY(2)) = ROBSU(J, MLNK_HDR2BODY(2))
    ENDDO
    CALL PUTDB('INIT_GBRAD', IVERSION, IRET, INFO, 0, ZINFO, 0)

    RC = ODB_REMOVE(IHANDLE, '@gbrad_body', POOLNO=IPOOLNO)
    INFO(1) = IBODY
    INFO(2) = IPOOLNO
    CALL GETATDB('@GBRAD_BODY', -1, INFO, 2)
    CALL PUTATDB('@GBRAD_BODY', -1, INFO, 2)
    RC = ODB_PACK(IHANDLE, '@gbrad_body', POOLNO=IPOOLNO)
  END IF


! For obstype=NRAINGG (17)
  IRET = 0
  IVERSION = 1
  CALL GETDB('INIT_RAINGG', IVERSION, IRET, INFO, 0, ZINFO, 0, &
            & -1, -1, IPOOLNO, -1, -1, -1)
  LLRAINGG = (IRET > 0)
!*AF  if (LLRAINGG .and. LERAINGG) THEN
  IF (LLRAINGG) THEN
    IROWS = IRET
    IOFFSET=0
    DO J=1, IRET
      ROBSU(J, MLNK_HDR2RAINGG(1)) = IOFFSET ! offset
      ROBSU(J, MLNK_HDR2RAINGG(2)) = 1 ! length
      IOFFSET = IOFFSET + 1
    ENDDO
    CALL PUTDB('INIT_RAINGG', IVERSION, IRET, INFO, 0, ZINFO, 0)

    RC = ODB_REMOVE(IHANDLE, '@raingg', POOLNO=IPOOLNO)
    INFO(1) = IROWS
    INFO(2) = IPOOLNO
    CALL GETATDB('@RAINGG', -1, INFO, 2)
    CALL PUTATDB('@RAINGG', -1, INFO, 2)
    RC = ODB_PACK(IHANDLE, '@raingg', POOLNO=IPOOLNO)

! raingg body part
    IRET = 0
    IVERSION = 2
    CALL GETDB('INIT_RAINGG', IVERSION, IRET, INFO, 0, ZINFO, 0, &
            & -1, -1, IPOOLNO, -1, -1, -1)
    DO J=1, IRET
      ROBSU(J, MLNK_RAINGG2RAINGG_BODY(1)) = ROBSU(J, MLNK_HDR2BODY(1)) ! offset
      ROBSU(J, MLNK_RAINGG2RAINGG_BODY(2)) = ROBSU(J, MLNK_HDR2BODY(2))
    ENDDO
    CALL PUTDB('INIT_RAINGG', IVERSION, IRET, INFO, 0, ZINFO, 0)

    RC = ODB_REMOVE(IHANDLE, '@raingg_body', POOLNO=IPOOLNO)
    INFO(1) = IBODY
    INFO(2) = IPOOLNO
    CALL GETATDB('@RAINGG_BODY', -1, INFO, 2)
    CALL PUTATDB('@RAINGG_BODY', -1, INFO, 2)
    RC = ODB_PACK(IHANDLE, '@raingg_body', POOLNO=IPOOLNO)
  END IF


!-- Create auxiliary tables if necessary

  IF (LLAUXILIARY_PRESENT) THEN
    IRET = 0
    IVERSION = 1
    CALL GETDB('INIT_AUXILIARY', IVERSION, IRET, INFO, 0, ZINFO, 0, &
            & -1, -1, IPOOLNO, -1, -1, -1)
    IROWS = IRET
    IOFFSET=0
    DO J=1, IRET
      ROBSU(J, MLNK_HDR2AUXILIARY(1)) = IOFFSET ! offset
      ROBSU(J, MLNK_HDR2AUXILIARY(2)) = 1 ! length
      IOFFSET = IOFFSET + 1
    ENDDO
    CALL PUTDB('INIT_AUXILIARY', IVERSION, IRET, INFO, 0, ZINFO, 0)
    
    RC = ODB_REMOVE(IHANDLE, '@auxiliary', POOLNO=IPOOLNO)
    INFO(1) = IROWS
    INFO(2) = IPOOLNO
    CALL GETATDB('@AUXILIARY', -1, INFO, 2)
    CALL PUTATDB('@AUXILIARY', -1, INFO, 2)
    RC = ODB_PACK(IHANDLE, '@auxiliary', POOLNO=IPOOLNO)

! Body part
    IRET = 0
    IVERSION = 2
    CALL GETDB('INIT_AUXILIARY', IVERSION, IRET, INFO, 0, ZINFO, 0, &
            & -1, -1, IPOOLNO, -1, -1, -1)
    DO J=1, IRET
      ROBSU(J, MLNK_AUXILIARY2AUXILIARY_BODY(1)) = ROBSU(J, MLNK_HDR2BODY(1)) ! offset
      ROBSU(J, MLNK_AUXILIARY2AUXILIARY_BODY(2)) = ROBSU(J, MLNK_HDR2BODY(2))
    ENDDO
    CALL PUTDB('INIT_AUXILIARY', IVERSION, IRET, INFO, 0, ZINFO, 0)

    RC = ODB_REMOVE(IHANDLE, '@auxiliary_body', POOLNO=IPOOLNO)
    INFO(1) = IBODY
    INFO(2) = IPOOLNO
    CALL GETATDB('@AUXILIARY_BODY', -1, INFO, 2)
    CALL PUTATDB('@AUXILIARY_BODY', -1, INFO, 2)
    RC = ODB_PACK(IHANDLE, '@auxiliary_body', POOLNO=IPOOLNO)
  ENDIF

!-- Create update tables

  IMXUPD = ODB_GETVAL(IHANDLE, '$nmxupd') ! This is the *TRUE* '$NMXUPD' as defined in data layout
  DO JUP=1, IMXUPD ! hardcoded value of max. number of updates
    IRET = 0
    IVERSION = JUP
    CALL GETDB('INIT_UPDATE', IVERSION, IRET, INFO, 0, ZINFO, 0, &
            & -1, -1, IPOOLNO, -1, -1, -1)
    IROWS = IRET
    DO J=1, IRET
      ROBSU(J, MLNK_HDR2UPDATE(1, JUP)) = ROBSU(J, MLNK_HDR2BODY(1)) ! offset
      ROBSU(J, MLNK_HDR2UPDATE(2, JUP)) = ROBSU(J, MLNK_HDR2BODY(2)) ! length
    ENDDO
    CALL PUTDB('INIT_UPDATE', IVERSION, IRET, INFO, 0, ZINFO, 0)
    
    CALL APPEND_NUM(CLTBLNAME, '@update_', JUP)
    RC = ODB_REMOVE(IHANDLE, CLTBLNAME, POOLNO=IPOOLNO)
    INFO(1) = IBODY
    INFO(2) = IPOOLNO
    CALL GETATDB('@UPDATE', JUP, INFO, 2)
    CALL PUTATDB('@UPDATE', JUP, INFO, 2)
    RC = ODB_PACK(IHANDLE, CLTBLNAME, POOLNO=IPOOLNO)
  ENDDO

  IF (LMONITOR_OBSTATFC) THEN
! Create fcdiagnostic and fcdiagnostic_body tables.
! It is possible here because we have created desc tables when creating input databases
    NMXFCDIAG = ODB_GETVAL(IHANDLE, '$nmxfcdiag')
    CALL GET_ENVIRONMENT_VARIABLE('NFCDIAG', CLENV)
    IF (CLENV /= ' ') THEN
      READ(CLENV,*) IFCDIAG
    ELSE
      IFCDIAG = 0  
    ENDIF
    IF (IFCDIAG > NMXFCDIAG) THEN
      WRITE(0,*) 'Error! You have more NFCDIAG than the maximum defined in cma.h', IFCDIAG, NMXFCDIAG
      CALL ODB_ABORT('CREATE_FCDIAG','update $nmxfcdiag in cma.h; parcma.F90, etc.')
    END IF
    IF (IFCDIAG > 0) THEN

! Update links for fcdiagnostic table in desc table
      ! Get the number of rows in hdr table for this pool
      RC = ODB_GETSIZE(IHANDLE,'@hdr',IHDR,ICOLS,POOLNO=IPOOLNO)

      IF (IHDR > 0) THEN
        RC = ODB_GETSIZE(IHANDLE,'@desc',IDESC,ICOLS,POOLNO=IPOOLNO)
        IF (IDESC > 0) THEN
          INFO(1) = -1  ! we will get what is present
        ELSE
          IDESC=1     ! one row per pool
          INFO(1) = 1 ! desc table does not exist; we will create it (one row per pool)
        ENDIF
        INFO(2) = IPOOLNO
        CALL GETATDB('@DESC', -1, INFO, 2)
        RC = ODB_REMOVE(IHANDLE, '@desc', POOLNO=IPOOLNO)
! update links
        DO J=1, IDESC
          ROBHDR(J, MLNK_DESC2FCDIAG(1)) = 0    ! offset
          ROBHDR(J, MLNK_DESC2FCDIAG(2)) = IHDR ! len
        ENDDO
        INFO(1) = 1
        CALL PUTATDB('@DESC', -1, INFO, 2) 
      ENDIF 

! Create fcdiagnostic hdr-like table 
! First get (offset,len) of body table to be able to set links properly
       RC = ODB_SELECT(IHANDLE,'update_fcdiag_links',ISIZE,ICOLS,POOLNO=IPOOLNO)
       IF (ISIZE > 0) THEN
         ALLOCATE(BODY_LINKS(ISIZE,0:ICOLS)) 
         RC = ODB_GET(IHANDLE,'update_fcdiag_links',BODY_LINKS,ISIZE,ICOLS,POOLNO=IPOOLNO)
         COLNAME(1)='LINKLEN(body)@hdr'
         COLNAME(2)='LINKOFFSET(body)@hdr'
         RC = ODB_VARINDEX(IHANDLE,'update_fcdiag_links',COLNAME(:),IDX=COLIDX(:))
         IDX_LEN_BODY = COLIDX(1)
         IDX_OFFSET_BODY = COLIDX(2)
         RC = ODB_CANCEL(IHANDLE,'update_fcdiag_links',POOLNO=IPOOLNO)

         INFO(1) = IHDR
         INFO(2) = IPOOLNO
         RC = ODB_REMOVE(IHANDLE, '@fcdiagnostic', POOLNO=IPOOLNO)
         CALL GETATDB('@FCDIAGNOSTIC',-1,INFO,2)
         DO J=1, IHDR
           SATHDR(J,MDB_MAX_FCDIAG_AT_FCDIAG) = IFCDIAG
           DO JUP = 1, NMXFCDIAG
             SATHDR(J, MLNK_FCDIAG2FCDIAG_BODY(1, JUP)) = BODY_LINKS(J, IDX_OFFSET_BODY) ! offset
             SATHDR(J, MLNK_FCDIAG2FCDIAG_BODY(2, JUP)) = BODY_LINKS(J, IDX_LEN_BODY) ! offset
           ENDDO
         ENDDO
         CALL PUTATDB('@FCDIAGNOSTIC', -1, INFO, 2)
         DEALLOCATE(BODY_LINKS)
       ENDIF

! Create fcdiagnostic_body tables (there are NFCDIAG tables to fill with NULL values)
      RC = ODB_GETSIZE(IHANDLE,'@body',IBODY,ICOLS,POOLNO=IPOOLNO)


      DO JUP=1, NMXFCDIAG
        CALL APPEND_NUM(CLTBLNAME, '@fcdiagnostic_body_', JUP)
        RC = ODB_REMOVE(IHANDLE, CLTBLNAME, POOLNO=IPOOLNO)
        INFO(1) = IBODY
        INFO(2) = IPOOLNO
        CALL GETATDB('@FCDIAGNOSTIC_BODY', JUP, INFO, 2)
        CALL PUTATDB('@FCDIAGNOSTIC_BODY', JUP, INFO, 2)
        RC = ODB_PACK(IHANDLE, CLTBLNAME, POOLNO=IPOOLNO)
      ENDDO

    ENDIF ! ifcdiag > 0
  ENDIF ! LMONITOR_OBSTATFC
ENDDO


END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('INIT_ODB_TABLES',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE INIT_ODB_TABLES
