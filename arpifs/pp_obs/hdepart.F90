SUBROUTINE HDEPART(KDOBS,KLEN,KDBDY,KMXBDY,KCDTYP_TOVS,&
                  &KCMBDY,KCURPO,KVNM,KPOS,PHOFX)

!**** *HDEPART* - Compute and save departures

!     E. ANDERSSON            ECMWF          01/04/99

!     PURPOSE
!     -------

!   COMPUTE DEPARTURES

!**   INTERFACE
!     ---------
!     *CALL* *HDEPART(KDOBS,KLEN,KDBDY,KCDTYP_TOVS,
!                     KCMBDY,KCURPO,KVNM,KPOS,PHOFX)*
!     WHERE KDOBS = First dimension, observations
!           KLEN  = Actual number of observations
!           KDBDY = Second dimension, data
!           KMXBDY= Actual maximum number of data.
!           KCDTYP_TOVS=Code type for TOVS
!           KCMBDY= Number of data in each report
!           KCURPO= Start position in ROBSAR of each report
!           KVNM  = ROBSAR variable numbers
!           KPOS  = Start position in ROBSAR of each datum body
!           PHOFX = On input:  Model equivalents of obs: H(x).
!                   On output: Normalized departure. (OBS-H(x))/OBS_ERROR

!        HDEPART is called from HOP

!**   METHOD
!     ------
!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     Erik Andersson  01/04/99 : Original
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMVAR   , ONLY : NSIM4D   ,NDIAG    ,NSIM4DL  ,NUPTRA
USE YOMCMA   , ONLY : NDEPLIST ,NRESUPD
USE YOMOBS   , ONLY : NDEPNO
USE YOMCT0   , ONLY : LCANARI  ,LOBSREF  ,LOBSC1   ,NCONF
USE YOMOBA   , ONLY : ROBSAR
USE YOMCMHDR , ONLY : NCMBFL   ,NCMBRIL  ,NCMLAT   ,NCMRLN
USE YOMCMBDY , ONLY : NCMFBL   ,NCMVNM   ,NCMPRL   ,NCMVAR   ,&
           &NCMOMN   ,NCMOMF   ,NCMFOE   ,NCMFGC1  ,NCMFGC2  ,&
           &NCMRBLN  ,NCMIFC1  ,NCMIFC2  ,NCMIOMN  ,NCMIOMSN ,&
           &NCMTORB  ,NCMESQN
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMANCS  , ONLY : RMDI
USE YOMVRTL  , ONLY : LOBSTL
USE YOMVNMB  , ONLY : NVNUMB
USE YOMCOCTP , ONLY : NGTHRB
USE QALBAR   , ONLY : NRESECR

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KDOBS,KLEN,KDBDY,KMXBDY,KCDTYP_TOVS
INTEGER_M, INTENT(IN) :: KCMBDY(KDOBS),KCURPO(KDOBS)
INTEGER_M, INTENT(IN) :: KVNM(KDOBS,KDBDY),KPOS(KDOBS,KDBDY)
REAL_B, INTENT(INOUT) :: PHOFX(KDOBS,KDBDY)

INTEGER_M :: JOBS,JBDY
INTEGER_M :: ICMBFL,ICMBRIL,IIVNM,IIPOS,IIPOSRD
REAL_B :: ZOBSV,ZOBSE,ZBIAS,ZDEP

#include "fcobs.h"

!     ------------------------------------------------------------------
!*
!        1.       Departures (obs-model)
!                 ----------------------

!*          1.1   Loop the data
DO JBDY=1,KMXBDY

!*          1.2   Loop the observations
!*                THIS LOOP VECTORIZES (on Fujitsu)
!OCL NOVREC
  DO JOBS=1,KLEN
    IF(JBDY > KCMBDY(JOBS)) CYCLE
    ICMBFL   = INTREA(ROBSAR(KCURPO(JOBS)+NCMBFL))
    ICMBRIL  = INTREA(ROBSAR(KCURPO(JOBS)+NCMBRIL))
    IIVNM=KVNM(JOBS,JBDY)
    IF (IIVNM == 0) CYCLE
    IIPOS=KPOS(JOBS,JBDY)
    IIPOSRD=IIPOS+ICMBFL+ICMBRIL

!*          1.2.1 Pick up observed value, bias and obs error
!                 As well as VarQC parameters
    ZOBSV=ROBSAR(IIPOS+NCMVAR)
    ZOBSE=ROBSAR(IIPOS+NCMFOE)
    IF(LOBSTL) THEN
      ZBIAS=_ZERO_
    ELSEIF(IIVNM == NVNUMB(50)) THEN
      ZBIAS=ROBSAR(IIPOS+NCMFBL+NCMRBLN+NCMTORB)
    ELSE
      ZBIAS=_ZERO_
    ENDIF

    IF(ZOBSV == RMDI .OR. ZBIAS == RMDI .OR. PHOFX(JOBS,JBDY) == RMDI) THEN
      ZDEP=RMDI
    ELSE

!*          1.2.2 Compute departure. Correct for bias
      ZDEP=ZOBSV-PHOFX(JOBS,JBDY)-ZBIAS

!*          1.2.3 For the incremental case, set ZDEP to
!                 (y-H(xb)-Hs(xs)+Hs(xsb))
      IF(NCONF == 131 .AND. .NOT.LOBSREF) THEN
        IF(LOBSTL) THEN
          ZDEP = ZDEP-ZOBSV+ROBSAR(IIPOSRD+NCMIFC1(NUPTRA+1))
        ELSE
          ZDEP = ZDEP-ROBSAR(IIPOSRD+NCMIFC2(NUPTRA+1))&
           &        + ROBSAR(IIPOSRD+NCMIFC1(NUPTRA+1))
        ENDIF
      ENDIF
    ENDIF

!*          1.2.4 Current departure

    IF (LCANARI) THEN
      ROBSAR(IIPOS+NRESECR) = ZDEP

    ELSE

      ROBSAR(IIPOS+NCMOMN)=ZDEP

!*          1.2.5 High resolution departure
!                 If NUPTRA=0 save FG-departure. For TOVS radiances this has
!                 been done immediately after 1D-Var.
      IF(LOBSC1) THEN
        IF(NUPTRA /= NRESUPD) THEN
          ROBSAR(IIPOSRD+NCMIFC1(NUPTRA+1))=ZDEP
        ENDIF
        IF(NUPTRA == 0) THEN
          IF(IIVNM /= NVNUMB(50) .OR. KCDTYP_TOVS == NGTHRB) THEN
            ROBSAR(IIPOS+NCMOMF) = ZDEP
          ENDIF
        ENDIF

!*          1.2.6 Low resolution departure
      ELSEIF(LOBSREF) THEN
        ROBSAR(IIPOSRD+NCMIFC2(NUPTRA+1))=ZDEP
  
!*          1.2.7 Save dep for certain simulations, as requested
      ELSEIF(NDIAG /= 0 .AND. NCONF == 131) THEN
        ROBSAR(IIPOSRD+NCMIOMN(NUPTRA+1))=ZDEP
        IF(NSIM4D /= NSIM4DL .AND. NDEPLIST(NSIM4D) == 1) THEN
          ROBSAR(IIPOSRD+NCMIOMSN(NDEPNO,NUPTRA+1))=ZDEP
        ENDIF
      ENDIF

!*          1.2.8 Redefine phofx as normalized departure
      IF(ZDEP == RMDI .OR. ZOBSE == RMDI) THEN
        PHOFX(JOBS,JBDY)=RMDI
      ELSE
        PHOFX(JOBS,JBDY)=ZDEP/ZOBSE
      ENDIF

    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE HDEPART
