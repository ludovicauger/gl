SUBROUTINE SUEFPBIP(LDBUF2,LDBIP,KFIELDS)

#include "tsmbkind.h"

USE PTRFPB2  , ONLY : MATS0    ,MAHS0    ,MATSI    ,MAFIS &
           &,MASDO    ,MADOU    ,MADOV    ,MAACT    ,NFPVT0
USE PTRFP4   , ONLY : NFLDFPP
USE YOMDIM   , ONLY : NFPPHYB
USE YOMFP4   , ONLY : NPHYFPB  ,NCFUFPB  ,NXFUFPB
USE YOMAFN   , ONLY : CNAMPDS  ,CNAMCDS  ,CNAMXDS  ,CNFIS &
             &,CNLSM  ,CNRDST   ,CNSDOG   ,CNST
USE YOMRFPDS , ONLY : NRFPOS
USE YOMFPC   , ONLY : NFPCLI

#ifdef DOC

!**** *SUEFPBIP: Set up the list of fields to be biperiodicised

!     Purpose.
!     --------
!          To set up the list of fields to be biperiodicised in order
!          to avoid useless computations.

!**   Interface.
!     ----------
!        *CALL* *SUEFPBIP(LDBUF2,LDBIP,KFIELDS)*

!     Explicit arguments :
!     --------------------
!        LDBUF2 : .TRUE. if secondary buffer list to setup
!        LDBIP  : .TRUE. if the field should be biperiodicised
!        KFIELDS: number of fields (dimension of LDBIP)

!     Implicit arguments :  See modules above
!     --------------------

!     Method.
!     -------
!        Use the subroutines for post-processing of physical fields
!        with one dummy word length for rows.

!     Externals.
!     ----------


!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Ryad El Khatib

!     Modifications.
!     --------------
!        Original : 99-02-17 from G. Radnoti (FPEZO2H)
!    Ryad El Khatib 00-04-13 - IKIND for fpnilphy
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE
INTEGER_M, INTENT(IN)  :: KFIELDS
LOGICAL, INTENT(IN)  :: LDBUF2
LOGICAL, INTENT(OUT) :: LDBIP(KFIELDS)

CHARACTER*16 CLNAME(KFIELDS)
REAL_B, ALLOCATABLE :: ZROW(:,:), ZCLI(:,:), ZAUX(:,:)
LOGICAL LLCLI(KFIELDS), LLNIL(KFIELDS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, IPROMA, IST, J, JFLD
INTEGER_M :: IKIND(KFIELDS)

!     ------------------------------------------------------------------

!*       1.    SETUP FIELDS NAMES
!              ------------------

IF (.NOT.LDBUF2) THEN
  DO JFLD=1,KFIELDS
    IF (NPHYFPB > 0.AND.JFLD <= NPHYFPB) THEN
      CLNAME(JFLD)=CNAMPDS(NFLDFPP(JFLD))
    ELSEIF (NCFUFPB > 0.AND.JFLD > NPHYFPB.AND.JFLD <= NPHYFPB+NCFUFPB) THEN
      CLNAME(JFLD)=CNAMCDS(NFLDFPP(JFLD))
    ELSEIF (NXFUFPB > 0.AND.JFLD > NPHYFPB+NCFUFPB) THEN
      CLNAME(JFLD)=CNAMXDS(NFLDFPP(JFLD))
    ENDIF
  ENDDO
ELSE
  CLNAME(:)=' '
  IF (MAFIS > 0) THEN
!         Interpolated orography
    CLNAME(MAFIS)=CNFIS
  ENDIF
  IF (MATS0 > 0) THEN
!         Surface temperature
    CLNAME(MATS0)=CNST
  ENDIF
  IF (MATSI > 0) THEN
!         Interpolated surface temperature
    CLNAME(MATSI)=CNRDST
  ENDIF
  IF (MAHS0 > 0) THEN
!         Relative surface moisture
    CLNAME(MAHS0)='SURFHUMI.RELATIV'
  ENDIF
  IF (MASDO > 0) THEN
!         Standard deviation of orography (times g)
    CLNAME(MASDO)=CNSDOG
  ENDIF
  IF (MADOU > 0) THEN
!         First component of vector anisotropy
    CLNAME(MADOU)='SURF.U.ANISO.DIR'
  ENDIF
  IF (MADOV > 0) THEN
!         Second component of vector anisotropy
    CLNAME(MADOV)='SURF.V.ANISO.DIR'
  ENDIF
  IF (MAACT > 0) THEN
!         Land-sea mask
    CLNAME(MAACT)=CNLSM
  ENDIF
ENDIF

!*       2.    SETUP DUMMY COMPUTATION ROWS
!              ----------------------------

IPROMA=1
IST=1
IEND=1
ALLOCATE(ZROW(IPROMA,KFIELDS))
ALLOCATE(ZCLI(IPROMA,NRFPOS))
ALLOCATE(ZAUX(IPROMA,NFPVT0))
ZROW(:,:)=_ZERO_
ZCLI(:,:)=_ZERO_
ZAUX(:,:)=_ZERO_

!        3.    DECIDE WHICH FIELDS TO BIPERIODICISE
!              ------------------------------------

LDBIP (:)=.TRUE.

LLCLI (:)=.FALSE.
IF (NFPCLI > 0) THEN
  CALL FPCLIPHY(KFIELDS,IST,IEND,ZROW,KFIELDS,IPROMA,LLCLI,ZCLI,&
   &NRFPOS,CLNAME)
ENDIF

LLNIL (:)=.FALSE.
IF (.NOT.LDBUF2) THEN
  IKIND(:)=1
  CALL FPNILPHY(KFIELDS,IST,IEND,ZROW,KFIELDS,IPROMA,LLNIL,ZAUX,&
   &NFPVT0,CLNAME,IKIND)
ENDIF

DO J=1,KFIELDS
  LDBIP(J)=.NOT.(LLNIL(J).OR.LLCLI(J))
ENDDO

DEALLOCATE(ZROW)
DEALLOCATE(ZCLI)
DEALLOCATE(ZAUX)

RETURN
END SUBROUTINE SUEFPBIP
