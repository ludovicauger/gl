SUBROUTINE HDEPART(KDOBS,KLEN,KDBDY,KMXBDY,KCDTYP_TOVS,&
                  &KCMBDY,KVNM,PHOFX)

!**** *HDEPART* - Compute and save departures

!     E. ANDERSSON            ECMWF          01/04/99

!     PURPOSE
!     -------

!   COMPUTE DEPARTURES

!**   INTERFACE
!     ---------
!     *CALL* *HDEPART(KDOBS,KLEN,KDBDY,KCDTYP_TOVS,
!                     KCMBDY,KVNM,PHOFX)*
!     WHERE KDOBS = First dimension, observations
!           KLEN  = Actual number of observations
!           KDBDY = Second dimension, data
!           KMXBDY= Actual maximum number of data.
!           KCDTYP_TOVS=Code type for TOVS
!           KCMBDY= Number of data in each report
!           KVNM  = body variable numbers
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
!     Antje Dethof    28/04/03 : Add bias correction for REO3 data
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMVAR   , ONLY : NDIAG    ,NUPTRA
USE YOMCMA   , ONLY : NRESUPD
USE YOMCT0   , ONLY : LCANARI  ,LOBSREF  ,LOBSC1   ,NCONF
USE YOMANCS  , ONLY : RMDI     ,RDEGREES
USE YOMVRTL  , ONLY : LOBSTL
USE YOMVNMB  , ONLY : NVNUMB
USE YOMCOCTP , ONLY : NGTHRB
USE YOMDB
USE QALBAR   , ONLY : NRESECR
USE YOMLUN   , ONLY : NULOUT

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KDOBS,KLEN,KDBDY,KMXBDY,KCDTYP_TOVS
INTEGER_M, INTENT(IN) :: KCMBDY(KDOBS)
INTEGER_M, INTENT(IN) :: KVNM(KDOBS,KDBDY)
REAL_B, INTENT(INOUT) :: PHOFX(KDOBS,KDBDY)

INTEGER_M :: JOBS,JBODY,IOBSTYP
INTEGER_M :: IIVNM,IBODY,IRESECR
REAL_B :: ZOBSV,ZOBSE,ZBIAS,ZDEP,ZLAT,ZLON

!     ------------------------------------------------------------------
#include "openmp_obs.h"
!*       0.       Define which departure type to implement
!                 ----------------------------------------

IF (LCANARI) THEN
  IF (NRESECR == 1) THEN
    IRESECR=MDBOMF
  ELSE
    IRESECR=MDBOMN
  ENDIF
ELSE
  IRESECR=MDBOMN
ENDIF

!     ------------------------------------------------------------------
!*       1.       Departures (obs-model)
!                 ----------------------

!*          1.1   Loop the data

DO JBODY=1,KMXBDY

!*          1.2   Loop the observations
!*                THIS LOOP VECTORIZES (on Fujitsu)

!OCL NOVREC
  DO JOBS=1,KLEN
    IOBSTYP = MOBHDR(JOBS,MDBOTP)
    ZLAT    = ROBHDR(JOBS,MDBLAT) * RDEGREES
    ZLON    = ROBHDR(JOBS,MDBLON) * RDEGREES
    IF(JBODY > KCMBDY(JOBS)) CYCLE

    IBODY=MLNKH2B(JOBS)+(JBODY-1)
    IIVNM=KVNM(JOBS,JBODY)
    IF(IIVNM == 0) CYCLE

!*          1.2.1 Pick up observed value, bias and obs error
!                 As well as VarQC parameters

    ZOBSV=ROBODY(IBODY,MDBVAR)
    ZOBSE=ROBODY(IBODY,MDBFOE)
    IF(LOBSTL) THEN
      ZBIAS=_ZERO_
    ELSEIF(IIVNM == NVNUMB(50)) THEN   ! brightness temp.
      ZBIAS=ROBODY(IBODY,MDBTORB)
    ELSEIF(IIVNM == NVNUMB(68)) THEN   ! reo3
      ZBIAS=ROBODY(IBODY,MDBTORB)
    ELSE
      ZBIAS=_ZERO_
    ENDIF

    IF(ZOBSV == RMDI .OR. ZBIAS == RMDI .OR. PHOFX(JOBS,JBODY) == RMDI) THEN
      ZDEP=RMDI
    ELSE

!*          1.2.2 Compute departure. Correct for bias

      ZDEP=ZOBSV-PHOFX(JOBS,JBODY)-ZBIAS

!*          1.2.3 For the incremental case, set ZDEP to
!                 (y-H(xb)-Hs(xs)+Hs(xsb))

      IF(NCONF == 131 .AND. .NOT.LOBSREF) THEN
        IF(LOBSTL) THEN
          ZDEP = ZDEP-ZOBSV+ROBODY(IBODY,MDBIFC1(NUPTRA+1))
        ELSE
          ZDEP = ZDEP-ROBODY(IBODY,MDBIFC2(NUPTRA+1))&
           &        + ROBODY(IBODY,MDBIFC1(NUPTRA+1))
        ENDIF
      ENDIF
    ENDIF

!*          1.2.4 Current departure

    ROBODY(IBODY,IRESECR)=ZDEP

!*          1.2.5 High resolution departure
!                 If NUPTRA=0 save FG-departure. For TOVS radiances this has
!                 been done immediately after 1D-Var.

    IF(LOBSC1) THEN
      IF(NUPTRA /= NRESUPD) THEN
        ROBODY(IBODY,MDBIFC1(NUPTRA+1))=ZDEP
      ENDIF
      IF(NUPTRA == 0) THEN
        IF(IIVNM /= NVNUMB(50) .OR. KCDTYP_TOVS == NGTHRB) THEN
          ROBODY(IBODY,MDBOMF) = ZDEP
        ENDIF
      ENDIF

!*          1.2.6 Departure from low resolution trajectory.

    ELSEIF(LOBSREF) THEN
      ROBODY(IBODY,MDBIFC2(NUPTRA+1))=ZDEP

!*          1.2.7 Departure from low resolution analysis

    ELSEIF(NDIAG /= 0 .AND. NCONF == 131) THEN
      ROBODY(IBODY,MDBIOMN(NUPTRA+1))=ZDEP
    ENDIF

!*          1.2.8 Redefine phofx as normalized departure

    IF(ZDEP == RMDI .OR. ZOBSE == RMDI) THEN
      PHOFX(JOBS,JBODY)=RMDI
    ELSE
      PHOFX(JOBS,JBODY)=ZDEP/ZOBSE
    ENDIF

  ENDDO
ENDDO

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE HDEPART
