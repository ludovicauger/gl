SUBROUTINE SUEFW


#include "tsmbkind.h"

USE YOMDFI   , ONLY : HWOPF    ,HWOPFA   ,HWREC    ,NTPDFI   ,&
            &NORDFI   ,NEDFI    ,NSTDFI   ,NSTDFIA  ,TAUS     ,&
            &TAUP     ,TAUC     ,RTDFI    ,RTDFIA   ,LRECURS

#ifdef DOC

!**** *SUEFW* -  Initialization of DFI weights

!     Purpose :  Computes filtering weights used during
!     -------       digital filter initialization


!** Interface :
!   ----------
!              *CALL* *SUEFW*

!              Explicit arguments :  None
!              -------------------

!              Implicit arguments :  Common YEMDFI
!              -------------------

!     Method.
!     ------
! recursive filter : y(n)= f[ x(n),x(n-i),y(n-i)  i<=NORDFI ]
!                        = g[ x(i)  0<=i<=2*NSTDFI ]         
! HWREC(i)         = weight of x(n-i) in f  i=1,NORDFI+1     
! HWREC(NORDFI+1+i)= weight of y(n-i) in f  i=1,NORDFI       
! HWREC(2*NORDFI+2)= delay (theor.)                          
! HWREC(2*NORDFI+3)= delay (effec.)                          
! HWOPF(i)= weight of x(i-1) in g  i=1,2*NSTDFI+1            
! --> RECFIL (Quick-Start, Flat-Delay, Butterworth)          

! non-recursive filter : y(n)= f[ x(n+i) -N<=i<=N ]          
! HWOPF(N+1+i)= weight of x(n-i) -N<=i<=N                    
! --> SIMFIL (Ideal low-pass, with or without Lanczos window)
! --> OPTFIL (Optimal)                                       
! --> DOLFIL (Dolph-Chebyshev, as a filter or a window)                               

!     Externals : DOLFIL, OPTFIL, SIMFIL, RECFIL
!     ---------

!     Reference :     Documentation of ARPEGE/ALADIN
!     ---------

!     Author :        G. Radnoti    *GMAP/MICECO*
!     ------

!     Modifications :
!     -------------
!        Original : 92-12-24
!        D. Giard : 93-07-28 NSTDFI,NSTDFICL checked in SUEDFI now
!                            RTDFI instead of TSTEP
!        D. Giard : 93-08-26 call to SIMPFIL ; second-order recursive filters
!        D. Giard : 93-10-26 higher order recursive filters
!        D. Giard : 95-02-20 adiabatic timestep and weights
!        D. Giard : 95-04-10 doctor form for OPTFIL
!        D. Giard : 96-01-18 Dolph-Chebyshev filters (DOLFIL)
!                            SIMPFIL-> SIMFIL; call to OPTFIL changed
!                            filter type now defined by NTPDFI
!                            no more filtering of boundary fields
!        P.Gauthier:99-10-07 Dolph-Chebyshev window added (NTPDFI = 5) 
!----------------------------------------------------------------------
#endif

IMPLICIT NONE

REAL_B :: ZWA(43)

!     LOCAL INTEGER SCALARS
INTEGER_M :: J

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLADFIL, LLPRINT

!     LOCAL REAL SCALARS
REAL_B :: ZS

! More details about filters ...
LLPRINT = NEDFI == 0

! Diabatic steps
IF (LRECURS) THEN
  CALL RECFIL(NTPDFI,NORDFI,TAUC,RTDFI,2*NSTDFI,HWREC,HWOPF)
ELSEIF (NTPDFI == 5) THEN
  CALL DOLFIL(TAUC,RTDFI,NSTDFI,.TRUE.,HWOPF)
ELSEIF (NTPDFI == 4) THEN
  CALL DOLFIL(TAUS,RTDFI,NSTDFI,.FALSE.,HWOPF)
ELSEIF (NTPDFI == 3) THEN
  CALL OPTFIL(TAUP,TAUS,RTDFI,NSTDFI,LLPRINT,HWOPF)
ELSEIF (NTPDFI == 2) THEN
  CALL SIMFIL(NSTDFI,.TRUE.,HWOPF)
ELSE
  CALL SIMFIL(NSTDFI,.FALSE.,HWOPF)
ENDIF

ZS= 0._JPRB
DO J=1,2*NSTDFI+1
  ZS= ZS + HWOPF(J)
ENDDO
IF (ABS(ZS-_ONE_) > 1.E-10_JPRB)&
  &CALL ABOR1(' SUEFW : SUM OF WEIGHTS IS NOT 1 !')

! Adiabatic steps
LLADFIL= (NSTDFIA /= NSTDFI) .AND.&
         &(NEDFI == 0.OR.NEDFI == 4.OR.NEDFI == 5.OR.NEDFI == 7)
IF (LLADFIL) THEN
  IF (LRECURS) THEN
    CALL RECFIL(NTPDFI,NORDFI,TAUC,RTDFIA,2*NSTDFIA,ZWA,HWOPFA)
  ELSEIF (NTPDFI == 5) THEN
    CALL DOLFIL(TAUC,RTDFIA,NSTDFIA,.TRUE.,HWOPFA)
  ELSEIF (NTPDFI == 4) THEN
    CALL DOLFIL(TAUS,RTDFIA,NSTDFIA,.FALSE.,HWOPFA)
  ELSEIF (NTPDFI == 3) THEN
    CALL OPTFIL(TAUP,TAUS,RTDFIA,NSTDFIA,LLPRINT,HWOPFA)
  ELSEIF (NTPDFI == 2) THEN
    CALL SIMFIL(NSTDFIA,.TRUE.,HWOPFA)
  ELSE
    CALL SIMFIL(NSTDFIA,.FALSE.,HWOPFA)
  ENDIF

  ZS= 0._JPRB
  DO J=1,2*NSTDFIA+1
    ZS= ZS + HWOPFA(J)
  ENDDO
  IF (ABS(ZS-_ONE_) > 1.E-10_JPRB)&
   &CALL ABOR1(' SUEFW : SUM OF ADIAB. WEIGHTS IS NOT 1 !')

ELSE
  DO J=1,181
    HWOPFA(J)= HWOPF(J)
  ENDDO
ENDIF

RETURN
END SUBROUTINE SUEFW
