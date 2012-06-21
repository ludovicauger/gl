SUBROUTINE INCVFILT(KDOBS,KLEN,KDBDY,KMXBDY,KCMBDY,KVNM)

!**** SUBROUTINE INCVFILT - Reject obs. with poor incremental convergence

!     Author: F. Bouttier ECMWF 26/3/2000

!     Purpose: To reduce the weight of observations that converge very poorly,
!              by inflating the assumed obs standard error.

!     Interface: Much like hdepart:
!           KDOBS = First dimension, observations
!           KLEN  = Actual number of observations
!           KDBDY = Second dimension, data
!           KMXBDY= Actual maximum number of data.
!           KCMBDY= Number of data in each report
!           KVNM  = ROBSAR variable numbers


!     Method: At a selected incremental outer loop update, diagnose the
!             ratio of increments at high vs low resolution whenever possible
!             from the observation array. If the badness exceeds a given ratio,
!             inflate the observation standard error steeply but smoothly in
!             order to reduce their weight in subsequent inner loops.

!     Modifications:
!      F.Bouttier      26/03/2000  : original
!      S.Saarinen      12/04/2000  : ODB-zation

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIMO  , ONLY : NOBTOT
USE YOMVAR   , ONLY : NUPTRA
USE YOMOBA   , ONLY : MOBPNT
USE YOMLUN   , ONLY : NULOUT
USE YOMVRTL  , ONLY : LINCV    ,LINCVDBG ,NUPINCV  ,ZINCVLIM ,&
            &         ZINCVSLOP
USE YOMCMHDR , ONLY : NCDTBP   ,NCDTOC
USE YOMNMEV  , ONLY : ND1EVENT
USE YOMANCS  , ONLY : RMDI
USE YOMDB    , ONLY : MOBODY   ,MOBHDR   ,ROBODY   ,MDBOCH   ,&
            &         MDBOTP   ,MDBESQN  ,MDBIFC1  ,MDBIOMN  ,&
            &         MDBFOE   ,MDBFLG   ,MDBDSTA  ,MDBDEV1  ,&
            &         MLNKH2B

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KDOBS,KLEN,KDBDY,KMXBDY
INTEGER_M, INTENT(IN) :: KCMBDY(KDOBS)
INTEGER_M, INTENT(IN) :: KVNM(KDOBS,KDBDY)

REAL_B :: ZHRCUR,ZHRPRE,ZLRPRE,ZHRINC,ZLRINC,ZRATIO,ZOBSE,ZINFL
INTEGER_M :: JBODY,JOBS,ICMBFL,ICMBRIL,IIVNM,IBODY, &
            &ICMOCH,ICDTYPE,ITYPE,ICMRLN,ISQN,IFLAG

#include "fcobs.h"

!     ------------------------------------------------------------------

WRITE(NULOUT,*) 'Filtering observations with bad incremental convergence'

! 0. Process all data in CMA array
DO JBODY=1,KMXBDY
!OCL NOVREC
  DO JOBS=1,KLEN
    IF(JBODY > KCMBDY(JOBS)) CYCLE
    IBODY=MLNKH2B(JOBS)+(JBODY-1)

    IIVNM=KVNM(JOBS,JBODY)
    IF (IIVNM == 0) CYCLE

    ICMOCH   = MOBHDR(JOBS,MDBOCH)
    ICDTYPE  = IBITS(ICMOCH, NCDTBP , NCDTOC )
    ITYPE    = MOBHDR(JOBS,MDBOTP)

    ZHRCUR=ROBODY(IBODY,MDBIFC1(NUPTRA+1))    ! current o-hr
    ZHRPRE=ROBODY(IBODY,MDBIFC1(NUPTRA))      ! previous o-hr and o-lr ini
    ZLRPRE=ROBODY(IBODY,MDBIOMN(NUPTRA))      ! last o-lr final
    ZOBSE=ROBODY(IBODY,MDBFOE)                ! obs error

    ! 2. Compute convergence ratio using paranoid security checks
    ZRATIO=0.
    IF ( (ZHRCUR/=RMDI).AND.(ZHRPRE/=RMDI).AND. &
         (ZLRPRE/=RMDI).AND.(ZOBSE/=RMDI)        ) THEN
      ZHRINC=ZHRPRE-ZHRCUR
      ZLRINC=ZHRPRE-ZLRPRE
      IF ( (ZOBSE>100.*TINY(ZOBSE)).AND.(ZLRINC>ZOBSE/2.) ) &
        ZRATIO=ABS(ZHRINC/ZLRINC-_ONE_)   ! Measures the lack of convergence
    ENDIF

    ! 3. Inflate obs error
    ZINFL=_ONE_+ZINCVSLOP*(ZRATIO-ZINCVLIM)
    ZOBSE=ZOBSE*MAX(_ONE_,ZINFL)

    ! 4. Put obs error, flags, events etc back into CMA
    ROBODY(IBODY,MDBFOE)=ZOBSE
    IF (ZRATIO>ZINCVLIM) THEN
      IF (LINCVDBG) &
        WRITE(NULOUT,*) 'INCV:type=',ITYPE,'/',ICDTYPE, &
                       &'ratio=',ZRATIO,'infl=',ZINFL
      IFLAG=MAX(0,MIN(3,NINT( ZINFL )))

      ISQN   = MOBODY(IBODY,MDBESQN)
      CALL NFLGDSE(MOBODY(IBODY,MDBFLG),'VARQC',IFLAG)
      IF(IFLAG >= 2) THEN
        MOBODY(IBODY,MDBDSTA) = ICHSTAT_REJECT( MOBODY(IBODY,MDBDSTA))
      ENDIF
      MOBODY(IBODY,MDBDEV1) = ICHEV1( MOBODY(IBODY,MDBDEV1),ND1EVENT(28))
    ENDIF
  
  ENDDO
ENDDO

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE INCVFILT

