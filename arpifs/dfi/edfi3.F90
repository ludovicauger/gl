SUBROUTINE EDFI3(LDIAB,KDIGLST,KDFI,LDIFH,PTSTEP,LDMPHYS,LDEPHYS,&
 & KNINDAT,KNSSSSS,PSPA3,PSPA2,PSPA1)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFD2D    ,&
 & NFLSUR   ,NSPEC2   ,NS3D  
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMCT0   , ONLY : NOPGMR   ,LTWOTL   ,LELAM    ,LSIDG    ,LOBSC1, &
 & NSTOP   ,LPC_OLD  ,LPC_FULL ,LPC_NOTR  
USE YOMCT2   , ONLY : NSTAR2   ,NSTOP2
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : TSTEP    ,TDT      ,NSITER   ,&
 & NCURRENT_ITER ,LSIMPLE_ITER ,LSIMPLE_LAST  
USE YOMPHY   , ONLY : LMPHYS
USE YOEPHY   , ONLY : LEPHYS
USE YOMFHD   , ONLY : LFGPHD
USE YOMINI   , ONLY : LSCRINI

#ifdef DOC

!**** *EDFI3*  - Controls integration for digital filter initialization
!                   on lowest level

!     Purpose.
!     --------
!     CONTROLS  DIGITAL FILTER INITIALIZATION ON LEVEL 3 (LOWEST LEVEL)

!**   Interface.
!     ----------
!        *CALL* *EDFI3(...)*

!        Explicit arguments :
!        --------------------
!        LDIAB: controls if filter is diabatic
!        KDIGLST: number of integration steps in one direction
!        KDFI   : indicates type of integration session (backw.,
!                   forw./1 , forw./2 , forw./1+2 )
!        LDIFH: controls horizontal diffusion backwards
!        KNINDAT,KNSSSSS: original starting model time (date,second)
!        PSTEP  : time-step
!        LDMPHYS,LDEPHYS: original values of physics switches
!        PSPA3...: accumulation arrays of spectral state variables

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------

!     Externals.
!     ----------
!       EREAST  : resets astronomical constants after each integration session
!       EDIGFIL : executes one accumulation step on arrays
!       UPDTIM
!       SUEHEL , SUHEG
!       SUHDU , SUFGPHD
!       STEPO , ELSRW
!       ZODIF0
!       OBSV , UPDOBS
!       USER_CLOCK

!     Reference.
!     ----------
!     ARPEGE/ALADIN DOCUMENTATION

!     Author.
!     -------
!       Gabor Radnoti GMAP/MICECO

!     Modifications.
!     --------------
!        Original : 92-12-24
!        D. Giard : 93-07-28 horizontal diffusion handled with CLCONF(9)
!        D. Giard : 93-09-17 correction of diabatic integrations
!        D. Giard : 94-01-24 : zonal diagnostics
!        K. YESSAD (APRIL 1994): unified horizontal diffusion scheme.
!        V. Ivanovici, D. Giard : 95-01-19 backward+forward filtering
!        Modified 95-06-06 by L.Isaksen : Reordering of spectral arrays
!        K. YESSAD (NOV 1995): removal of HDC horizontal diffusion scheme.
!        M.Hamrud : 95-10-20 Changed CLCONF
!        M. TOLSTYKH (OCT 1996) Fourier space horizontal diffusion
!        D.Dent   : 97-10-03 replace SECOND by USER_CLOCK
!        D. Giard : 98-01-29 : non-hydrostatic
!        D. Giard : 98-01-29 : horizontal diffusion for adiabatic time-steps
!        D. Giard : 98-08-27 : modifications for finalisation
!        C.Temperton : 99-08-16 : removed redundant RKROMA
!        M.Hamrud : 99-07-25 : Remove Matsuno
!        D. Giard : 00-07-07 : predictor-corrector scheme; update
!        D. Giard : 00-07-11 : screening for finalisation
!        A. Bogatchev : 02-03-29 : Introducing of LPC_XXXX keys for PC NH
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

LOGICAL                          :: LDIAB ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KDIGLST ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KDFI ! UNDETERMINED INTENT
LOGICAL           ,INTENT(IN)    :: LDIFH 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSTEP 
LOGICAL           ,INTENT(IN)    :: LDMPHYS 
LOGICAL           ,INTENT(IN)    :: LDEPHYS 
INTEGER(KIND=JPIM)               :: KNINDAT ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KNSSSSS ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PSPA3(NFLSUR,NSPEC2,NS3D) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PSPA2(NSPEC2,NFD2D) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PSPA1(NFLEVL,2) ! UNDETERMINED INTENT
INTEGER(KIND=JPIM) :: IACTIM, IDEC, ISIGN, ISTART, ISTEP, ISTOP, JSITER, JST, JSTEP

LOGICAL :: LLWRITE, LLOBSC1, LLSLOT

REAL(KIND=JPRB) :: ZT1, ZT2

INTERFACE
#include "user_clock.h"
END INTERFACE

#include "abor1.intfb.h"
#include "chkobtim.intfb.h"
#include "edigfil.intfb.h"
#include "elsrw.intfb.h"
#include "ereast.intfb.h"
#include "obsv.intfb.h"
#include "stepo.intfb.h"
#include "suehel.intfb.h"
#include "sufgphd.intfb.h"
#include "suhdu.intfb.h"
#include "suheg.intfb.h"
#include "updobs.intfb.h"
#include "updtim.intfb.h"

CHARACTER :: CLCONF*9, CLDAYF*39, CLTIMEOD*10, CL1*1, CL4*1, CL6*1, CL9*1
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!* 1.  Set up for different DFI sessions
!      ---------------------------------

IF (LHOOK) CALL DR_HOOK('EDFI3',0,ZHOOK_HANDLE)
CLCONF(1:1)='0'
CLCONF(2:2)='A'
CLCONF(3:3)='A'
CLCONF(4:4)='A'
CLCONF(5:5)='0'
CLCONF(6:6)='0'
CLCONF(7:7)='A'
CLCONF(8:8)='A'
! CLCONF(9:9)='A' if horizontal diffusion required, 'I' else

LLWRITE=.FALSE.
LLOBSC1=.FALSE.
IACTIM=1

!                              *********************************
!        1.1   DFI session:    *        BACKWARD               *
!                              *********************************

IF (KDFI == 1) THEN
  ISTART= 0
  TSTEP=-PTSTEP
  LMPHYS=.FALSE.
  LEPHYS=.FALSE.
  CLCONF(9:9)='I'
  IF (LDIAB) THEN
    ISTOP= KDIGLST-1
  ELSE
    ISTOP= KDIGLST
  ENDIF
!                              *********************************
!        1.2   DFI session:    *          FORWARD/1:           *
!                              *********************************
ELSEIF (KDFI == 2) THEN
  ISTART= 0
  TSTEP=PTSTEP
  LMPHYS=LDMPHYS
  LEPHYS=LDEPHYS
  CLCONF(9:9)='A'
  IF (LDIAB) THEN
    ISTOP= KDIGLST-1
  ELSE
    ISTOP= KDIGLST
  ENDIF
!                              *********************************
!        1.3   DFI session:    *        FORWARD/2:             *
!                              *********************************
ELSEIF (KDFI == 3) THEN
  ISTART= 0
  ISTOP= KDIGLST
  TSTEP=PTSTEP
  IF (LDIAB) THEN
    LMPHYS=LDMPHYS
    LEPHYS=LDEPHYS
    CLCONF(9:9)='A'
  ELSE
    LMPHYS=.FALSE.
    LEPHYS=.FALSE.
    CLCONF(9:9)='I'
  ENDIF
!                              *********************************
!        1.4   DFI session:    *        FORWARD/1 & 2:         *
!                              *********************************
ELSEIF (KDFI == 4) THEN
  ISTART= 0
  ISTOP= 2*KDIGLST
  TSTEP=PTSTEP
  IF (LDIAB) THEN
    LMPHYS=LDMPHYS
    LEPHYS=LDEPHYS
    CLCONF(9:9)='A'
  ELSE
    LMPHYS=.FALSE.
    LEPHYS=.FALSE.
    CLCONF(9:9)='I'
  ENDIF
  LLWRITE=.TRUE.
  LLOBSC1=LOBSC1 .AND. LSCRINI
!                              *********************************
!        1.5   DFI session:    *   ONE STEP FORWARD FOR MDDFI  *
!                              *********************************
ELSEIF (KDFI == 5) THEN
  ISTART= 0
  ISTOP= 0
  TSTEP=PTSTEP
  LMPHYS=.FALSE.
  LEPHYS=.FALSE.
  CLCONF(9:9)='I'
!                              *********************************
!        1.6   DFI session:    *   BACKWARD AND FORWARD        *
!                              *********************************
ELSEIF (KDFI == 6) THEN
  ISTART=0
  ISTOP=2*KDIGLST
  IF (LDIAB) THEN
    TSTEP=PTSTEP
    LMPHYS=LDMPHYS
    LEPHYS=LDEPHYS
    ISIGN=1
    CLCONF(9:9)='A'
  ELSE
    TSTEP=-PTSTEP
    LMPHYS=.FALSE.
    LEPHYS=.FALSE.
    ISIGN=-1
    CLCONF(9:9)='I'
  ENDIF

ELSE
  CALL ABOR1(' UNKNOWN OPTION FOR EDFI3')
ENDIF
IF (LDIFH) CLCONF(9:9)='A'

CL1=CLCONF(1:1)
CL4=CLCONF(4:4)
CL6=CLCONF(6:6)
CL9=CLCONF(9:9)
IF (CL9 == 'A') THEN
  LFGPHD = .TRUE.
ELSEIF (CL9 == 'I') THEN
  LFGPHD = .FALSE.
ELSE
  CALL ABOR1(' UNKNOWN CHOICE FOR HORIZONTAL DIFFUSION IN EDFI3')
ENDIF

CALL EREAST(KDFI,KDIGLST,KNINDAT,KNSSSSS,IDEC)

!-----------------------------------------------------------------

!* 2.  Temporal loop
!      -------------

NSTAR2=ISTART
NSTOP2=ISTOP
IF (LLOBSC1) NSTOP =ISTOP

DO JSTEP=ISTART,ISTOP

  CALL USER_CLOCK(PTOTAL_CP=ZT1)

!        2.1  Filter accumulation if necessary

  JST = JSTEP
  IF (KDFI == 1)                                 JST=-JSTEP
  IF ((KDFI == 2.AND.LDIAB).OR.(KDFI == 4).OR.(KDFI == 6))JST=JSTEP-KDIGLST
  IF ((KDFI == 2.AND..NOT.LDIAB).OR.(KDFI == 5)) JST=JSTEP-KDIGLST-1
  IF ( (KDFI == 1.AND..NOT.LDIAB) .OR.&
   & (KDFI == 2.AND.(LDIAB.OR.JSTEP > 0)) .OR.&
   & (KDFI == 3.AND.(LDIAB.OR.JSTEP > 0)) .OR.&
   & (KDFI == 4) .OR. (KDFI == 6) )&
   & CALL  EDIGFIL(JST,KDIGLST,PSPA3,PSPA2,PSPA1,LDIAB)  

!        2.2  Coupling

  IF (LELAM) THEN
    IF (KDFI == 4) THEN
      NSTEP=JSTEP
    ELSEIF (KDFI == 6) THEN
      NSTEP=ISIGN*JSTEP+MAX(0,ISIGN)*IDEC
    ELSE
      NSTEP=JST
    ENDIF
    NSTAR2=0
    CALL ELSRW(.TRUE.)
    NSTAR2=ISTART
  ENDIF

!        2.3  Current value of the time step length

  IF (JSTEP == 0.OR. LTWOTL) THEN
    TDT=TSTEP
  ELSE
    TDT=2.0_JPRB*TSTEP
  ENDIF
  CALL UPDTIM(JSTEP,TDT,TSTEP,.FALSE.)

!        2.4  Reset semi-implicit solver in the multilevel model
!             Reset horizontal diffusion

  IF (LELAM) THEN
    IF (NFLEVG > 1) CALL SUEHEL(JSTEP)
  ELSE
    IF (LSIDG) CALL SUHEG
    IF (CL9 == 'A') THEN
      IF (NOPGMR == 2) CALL SUHDU
      IF (NOPGMR == 4) CALL SUFGPHD
    ENDIF
  ENDIF

!        2.5  Time step

!       Reset YOMCT3
  NSTEP=JSTEP

! Write fields at half the time-span for finalisation
  IF (LLWRITE.AND.NSTEP == IDEC) THEN
    CLCONF(1:1)='A'
  ELSE
    CLCONF(1:1)=CL1
  ENDIF

! Prepare screening
  IF (LLOBSC1) THEN
    LLSLOT=.FALSE.
    CALL CHKOBTIM(LLSLOT,IACTIM)
    IF(LLSLOT) THEN
      CLCONF(6:6)='V'
    ELSE
      CLCONF(6:6)=CL6
    ENDIF
  ENDIF

! Non-hydrostatic or RUBC or predictor-corrector time-step
  IF (NSITER > 0.AND.(LPC_OLD.OR.LPC_NOTR.OR.LPC_FULL)) THEN

    NCURRENT_ITER=0
    CLCONF(9:9)='T'
    CALL STEPO(CLCONF)
    CLCONF(1:1)=CL1
    CLCONF(6:6)=CL6

    DO JSITER=1,NSITER-1
      NCURRENT_ITER=JSITER
      IF (LSIMPLE_ITER) THEN
        CLCONF(4:4)='S'
        CLCONF(9:9)='S'
      ELSE
        CLCONF(4:4)='T'
        CLCONF(9:9)='T'
      ENDIF
      CALL STEPO(CLCONF)
    ENDDO

    NCURRENT_ITER=NSITER
    IF (LSIMPLE_LAST) THEN
      CLCONF(4:4)='S'
    ELSE
      CLCONF(4:4)='T'
    ENDIF
    CLCONF(9:9)=CL9
    CALL STEPO(CLCONF)
    CLCONF(4:4)=CL4

! Ordinary time step
  ELSE
    NCURRENT_ITER=0
    CALL STEPO(CLCONF)
  ENDIF

!        2.6  Printings

  IF (KDFI == 1) THEN
    ISTEP=-NSTEP
  ELSEIF (KDFI == 2) THEN
    ISTEP=NSTEP
  ELSEIF (KDFI == 3) THEN
    ISTEP=NSTEP+KDIGLST
  ELSEIF (KDFI == 4) THEN
    ISTEP=NSTEP
  ELSEIF (KDFI == 5) THEN
    ISTEP=-1
  ELSEIF (KDFI == 6) THEN
    ISTEP=ISIGN*NSTEP
  ENDIF

  CALL USER_CLOCK(PTOTAL_CP=ZT2)
  CALL DATE_AND_TIME(TIME=CLTIMEOD)
  IF ((KDFI == 1).AND.(ISTEP == 0)) THEN
    WRITE (UNIT=CLDAYF,FMT=&
     & '(1X,A,'':'',A,'':'',A,1X,''DFI STEP   -'',I1,&
     & ''/'',I3,'' +CPU='',F6.3)')&
     & CLTIMEOD(1:2),CLTIMEOD(3:4),CLTIMEOD(5:6),&
     & ISTEP,2*KDIGLST,ZT2-ZT1  
  ELSE
    WRITE (UNIT=CLDAYF,FMT=&
     & '(1X,A,'':'',A,'':'',A,1X,''DFI STEP '',SP,I4,SS,&
     & ''/'',I3,'' +CPU='',F6.3)')&
     & CLTIMEOD(1:2),CLTIMEOD(3:4),CLTIMEOD(5:6),&
     & ISTEP,2*KDIGLST,ZT2-ZT1  
  ENDIF
  WRITE(NULERR,*) CLDAYF
  WRITE (UNIT=NULOUT, FMT='(A39)') CLDAYF

ENDDO

!-----------------------------------------------------------------

!* 3.  Reset YOMCT3
!      ------------

! Last call for screening
IF (LLOBSC1) THEN
  CLCONF='0AA00V000'
  WRITE(NULOUT,'('' NSTEP ='',I6,'' OBSV    '',A9)') NSTEP,CLCONF
  CALL OBSV('DI')
  CALL UPDOBS(1)
ENDIF

NSTEP=0

IF (LHOOK) CALL DR_HOOK('EDFI3',1,ZHOOK_HANDLE)
END SUBROUTINE EDFI3
