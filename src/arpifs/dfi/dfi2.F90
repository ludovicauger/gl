SUBROUTINE DFI2(KDFITYP,LDIAB,LDCOR,KSTDFI,PSTEP,KSTDFIA,PSTEPA,LDIFH)

!**** *DFI2*  - Controls integration for digital filter initialization

!     Purpose.
!     --------
!     CONTROLS  DIGITAL FILTER INITIALIZATION ON LEVEL 2

!**   Interface.
!     ----------
!        *CALL* *DFI2(...)*

!        Explicit arguments :
!        --------------------
!        KDFITYP: 1..6 option for DFI type
!        LDIAB  : controls if filter is diabatic
!        LDCOR  : controls if correction is necessary in case of diabatic filter
!        KSTDFI : number of diab. integration steps in one direction
!        PSTEP  : diabatic time step for dfi
!        KSTDFIA: number of adiab. integration steps in one direction
!        PSTEPA : adiabatic time step for dfi
!        LDIFH  : controls horizontal diffusion for adiabatic integrations

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------

!     Externals.
!     ----------
!       DFI3   : deepest level DFI control routine
!       ZEROACU: sets accumulation arrays zero
!       COPSP  : duplicates spectral state vectors
!       DIFSP  : calculates difference of two sets of fields
!       CORSP  : calculates difference of two sets of fields
!       REAST  : resets astronomical constants after each integration session
!       SUGRIDF : initialize gridpoint fields
!       EINTFAC : interface for SPA1 (specific ALADIN-glob. array)

!     Reference.
!     ----------
!     ARPEGE/ALADIN DOCUMENTATION

!     Author.
!     -------
!      Gabor Radnoti GMAP/MICECO
!      Original : 92-12-24

!     Modifications.
!     --------------
!      P. Smolikova 02-09-30 : interface to SUSPEC for d4 in NH
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      M.Hamrud      01-Dec-2005 Generalized IO scheme
!      R. El Khatib  26-Nov-2008  Cleaning
!      K. Yessad: Sep 2010 : organigramme simplification.
!      L Auger Mai 2011 key LFIX_DFI2 should be yes on to be removed later, false allow to reproduce the bug present in
!      cycles before cy37
!      T. Aspelien May 2011: DFI3 needs two different calls depending on YQ%LGP
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCST   , ONLY : RDAY
USE YOMDIM   , ONLY : NFLEVL   ,NFD2D    ,NFLSUR   ,NSPEC2   ,NS3D, NFLEVG
USE YOMCT0   , ONLY : NSTOP    ,LELAM    ,LOBSC1   ,LSPRT
USE YOMCT2   , ONLY : NSTAR2   ,NSTOP2
USE YOMDYN   , ONLY : TSTEP
USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
USE YOMSP    , ONLY : SPA3     ,SPA2  ,SPOR ,SPD2D
USE YOMPHY   , ONLY : LMPHYS   ,LREASUR
USE YOEPHY   , ONLY : LEPHYS
USE YOMINI   , ONLY : LBIAS    ,LINCR    ,LSCRINI, LFIX_DFI2
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : NGPTOT
USE YOM_YGFL , ONLY : YQ

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDFITYP 
LOGICAL           ,INTENT(IN)    :: LDIAB
LOGICAL           ,INTENT(IN)    :: LDCOR 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTDFI
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSTEP
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTDFIA
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSTEPA
LOGICAL           ,INTENT(IN)    :: LDIFH

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZDSPA3(NFLSUR,NSPEC2,NS3D),   ZCSPA3(NFLSUR,NSPEC2,NS3D)
REAL(KIND=JPRB) :: ZDSPD2D(NSPEC2,NFD2D),   ZCSPD2D(NSPEC2,NFD2D)
REAL(KIND=JPRB) :: ZDSPA1(NFLEVL,2),   ZCSPA1(NFLEVL,2),   ZUVAVG(NFLEVL,2)

INTEGER(KIND=JPIM) :: IDEC, IDFI, ININDAT, INSSSSS, ISTAR2, ISTOP, ISTOP2, JL
INTEGER(KIND=JPIM) :: IIDEC, IA, ID, IDAT, IDAY, IM, ISSS
INTEGER(KIND=JPIM) :: ILMOIS(12)

LOGICAL :: LLEPHYS, LLMPHYS, LLSPOR

REAL(KIND=JPRB) :: ZEPS, ZTSTEP, ZEPL
REAL(KIND=JPRB),POINTER :: ZSPUB(:), ZSPVB(:)
REAL(KIND=JPRB),TARGET :: ZSPA1(NFLSUR,2)
REAL(KIND=JPRB),ALLOCATABLE :: ZDGFLGPQ(:,:),ZCGFLGPQ(:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "copsp.intfb.h"
#include "corsp.intfb.h"
#include "dfi3.intfb.h"
#include "difsp.intfb.h"
#include "eintfac.intfb.h"
#include "reast.intfb.h"
#include "updcal.intfb.h"
#include "zeroacu.intfb.h"
#include "sugridf.intfb.h"
#include "suspec.intfb.h"
#include "copgfl.intfb.h"
#include "corgfl.intfb.h"
#include "especrt.intfb.h"
#include "specrt.intfb.h"


#include "fcttim.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DFI2',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------


!*       0.    Initialize local variables and arrays
!              -------------------------------------
IF (YQ%LGP) THEN
    ALLOCATE(ZDGFLGPQ(NGPTOT,NFLEVG))
    ALLOCATE(ZCGFLGPQ(NGPTOT,NFLEVG))
END IF



ZEPS= 1.E-14_JPRB
ZEPL= 1._JPRB
LLSPOR =.FALSE.
ZSPUB=> ZSPA1(:,1)
ZSPVB=> ZSPA1(:,2)

WRITE (NULOUT,*) 'CALL TO DFI',KDFITYP


CALL ZEROACU(ZDSPA3,ZDSPD2D,ZDSPA1,ZDGFLGPQ)
IF (LELAM)  CALL EINTFAC(ZUVAVG,1)
CALL COPSP(ZCSPA3,ZCSPD2D,ZCSPA1,SPA3,SPD2D,ZUVAVG)

!*       1. save constants to local ones before overwriting
!           -----------------------------------------------

LLMPHYS  = LMPHYS
LLEPHYS  = LEPHYS
ZTSTEP   = TSTEP
ISTAR2   = NSTAR2
ISTOP2   = NSTOP2
ISTOP    = NSTOP
NSTAR2   = 999
NSTOP2   = 999
NSTOP    = 999
ININDAT  = NINDAT
INSSSSS  = NSSSSS

!*       2. Launching different DFI sessions
!           --------------------------------

IF (KDFITYP < 6) THEN
!                              *********************************
!        2.1   DFI session:    * BACKWARD:      IDFI=====1     *
!                              *********************************

  IDFI=1
  IF (YQ%LGP) THEN
    CALL DFI3(LDIAB,KSTDFIA,IDFI,LDIFH,PSTEPA,LLMPHYS,LLEPHYS,&
     & ININDAT,INSSSSS,ZDSPA3,ZDSPD2D,ZDSPA1,ZDGFLGPQ)  
  ELSE
    CALL DFI3(LDIAB,KSTDFIA,IDFI,LDIFH,PSTEPA,LLMPHYS,LLEPHYS,&
     & ININDAT,INSSSSS,ZDSPA3,ZDSPD2D,ZDSPA1)  
  ENDIF
  IF (.NOT.LDIAB) THEN
    CALL COPSP(SPA3,SPD2D,ZUVAVG,ZCSPA3,ZCSPD2D,ZCSPA1)
  IF (YQ%LGP) THEN
    CALL COPGFL(YQ,ZCGFLGPQ)
  ENDIF
    IF (LELAM)  CALL EINTFAC(ZUVAVG,-1)
  ENDIF

!                             *********************************
!*       2.2   DFI session:   * FORWARD/1:     IDFI=====2     *
!                             *********************************
  IDFI=2
  IF (YQ%LGP) THEN
    IF (LDIAB) CALL DFI3(LDIAB,KSTDFI,IDFI,LDIFH,PSTEP,LLMPHYS,LLEPHYS,&
     & ININDAT,INSSSSS,ZDSPA3,ZDSPD2D,ZDSPA1,ZDGFLGPQ)  
  ELSE
    IF (LDIAB) CALL DFI3(LDIAB,KSTDFI,IDFI,LDIFH,PSTEP,LLMPHYS,LLEPHYS,&
     & ININDAT,INSSSSS,ZDSPA3,ZDSPD2D,ZDSPA1)  
  ENDIF
  IF (LDIAB.AND.LDCOR) THEN
    IF (LELAM)  CALL EINTFAC(ZUVAVG,1)
    CALL CORSP(ZCSPA3,ZCSPD2D,ZCSPA1,SPA3,SPD2D,ZUVAVG)
    CALL CORGFL(YQ,ZCGFLGPQ)
  ENDIF

!                             *********************************
!        2.3   DFI session:   * FORWARD/2:     IDFI=====3     *
!                             *********************************

  IDFI=3
  IF (YQ%LGP) THEN
    CALL DFI3(LDIAB,KSTDFI,IDFI,LDIFH,PSTEP,LLMPHYS,LLEPHYS,&
     & ININDAT,INSSSSS,ZDSPA3,ZDSPD2D,ZDSPA1,ZDGFLGPQ)  
  ELSE
    CALL DFI3(LDIAB,KSTDFI,IDFI,LDIFH,PSTEP,LLMPHYS,LLEPHYS,&
     & ININDAT,INSSSSS,ZDSPA3,ZDSPD2D,ZDSPA1)  
  ENDIF
  IF (.NOT.LDIAB .AND. ABS(PSTEP-PSTEPA) > ZEPS)&
   & CALL ABOR1('DFI2 :  DIAB. AND ADIAB. TIMESTEPS DIFFER')  

ELSEIF (KDFITYP == 6) THEN

!                           *********************************
!        2.4   DFI session: * FORWARD  :     IDFI=====4     *
!                           *********************************

  LSCRINI= LOBSC1
  IF (LSCRINI .AND. ABS(ISTOP*ZTSTEP - 2*KSTDFI*PSTEP) >= ZEPL)&
   & CALL ABOR1('DFI2 : SPANS FOR FINALISATION AND SCREENING DIFFER')  

  IDFI=4
  IF (YQ%LGP) THEN
    CALL DFI3(LDIAB,KSTDFI,IDFI,LDIFH,PSTEP,LLMPHYS,LLEPHYS,&
     & ININDAT,INSSSSS,ZDSPA3,ZDSPD2D,ZDSPA1,ZDGFLGPQ)  
  ELSE
    CALL DFI3(LDIAB,KSTDFI,IDFI,LDIFH,PSTEP,LLMPHYS,LLEPHYS,&
     & ININDAT,INSSSSS,ZDSPA3,ZDSPD2D,ZDSPA1)  
  ENDIF

ELSEIF (KDFITYP == 7) THEN

!                              *********************************
!        2.5   DFI session:    * BACKWARD+FORWARD : IDFI=====6 *
!                              *********************************

  IDFI=6
  IF (YQ%LGP) THEN
    CALL DFI3(.FALSE.,KSTDFIA,IDFI,LDIFH,PSTEPA,LLMPHYS,LLEPHYS,&
   & ININDAT,INSSSSS,ZDSPA3,ZDSPD2D,ZDSPA1,ZDGFLGPQ)
  ELSE
    CALL DFI3(.FALSE.,KSTDFIA,IDFI,LDIFH,PSTEPA,LLMPHYS,LLEPHYS,&
   & ININDAT,INSSSSS,ZDSPA3,ZDSPD2D,ZDSPA1)  
  ENDIF
  CALL COPSP(SPA3,SPD2D,ZUVAVG,ZDSPA3,ZDSPD2D,ZDSPA1)
  IF (YQ%LGP) THEN
   CALL COPGFL(YQ,ZDGFLGPQ)
  ENDIF
  IF (LELAM)  CALL EINTFAC(ZUVAVG,-1)
  WRITE (NULOUT,*) 'SET ACCUMULATED VARIABLES TO ZERO',KDFITYP
  CALL ZEROACU(ZDSPA3,ZDSPD2D,ZDSPA1,ZDGFLGPQ)
  IF (YQ%LGP) THEN
    CALL DFI3( LDIAB ,KSTDFI ,IDFI,LDIFH,PSTEP ,LLMPHYS,LLEPHYS,&
     & ININDAT,INSSSSS,ZDSPA3,ZDSPD2D,ZDSPA1,ZDGFLGPQ)  
  ELSE
    CALL DFI3( LDIAB ,KSTDFI ,IDFI,LDIFH,PSTEP ,LLMPHYS,LLEPHYS,&
     & ININDAT,INSSSSS,ZDSPA3,ZDSPD2D,ZDSPA1)  
  ENDIF
ENDIF

!*       3. Reset original constants and surface fields
!           -------------------------------------------

IF (KDFITYP == 6) THEN
  IDFI=998
ELSE
  IDFI=999
ENDIF
CALL REAST(IDFI,KSTDFI,ININDAT,INSSSSS,IDEC)
IF (LREASUR) THEN
  IF (IDFI == 999) THEN
    CALL SUGRIDF(0,SPOR,LLSPOR)
  ELSE
    IDAT= NINDAT
    ISSS= NSSSSS

    ID= NDD(IDAT)
    IM= NMM(IDAT)
    IA= NCCAA(IDAT)
    IDAY= NINT(RDAY)
    IIDEC= ISSS/IDAY
    IF (IIDEC /= 0) THEN
      CALL UPDCAL(ID,IM,IA,IIDEC,ID,IM,IA,ILMOIS,NULOUT)
      IDAT= IA*10000+IM*100+ID
      ISSS= MOD(ISSS,IDAY)
    ENDIF

    NINDAT= IDAT
    NSSSSS= ISSS
    CALL SUGRIDF(8,SPOR,LLSPOR)
  ENDIF
ENDIF
LMPHYS = LLMPHYS
LEPHYS = LLEPHYS
TSTEP  = ZTSTEP
NSTAR2 = ISTAR2
NSTOP2 = ISTOP2
NSTOP  = ISTOP

!*       4. Compute final spectral fields
!           -----------------------------

IF ((LDCOR.AND.LDIAB) .OR. (LBIAS.AND.IDFI == 999)) THEN
  CALL DIFSP(SPA3,SPD2D,ZUVAVG,ZDSPA3,ZDSPD2D,ZDSPA1,&
   & ZCSPA3,ZCSPD2D,ZCSPA1)  
  IF (LELAM)  CALL EINTFAC(ZUVAVG,-1)
ELSEIF (LBIAS) THEN
  CALL SUSPEC(SPA3,SPA2,ZSPA1,KFILE=8)
  IF (LFIX_DFI2) THEN
     IF (LSPRT) THEN
        IF (LELAM) THEN
           CALL ESPECRT(0)
        ELSE
           CALL SPECRT(0)
        ENDIF
     ENDIF
  ENDIF
  IF (LELAM) THEN
     DO JL=1,NFLEVL
        ZUVAVG(JL,1)=ZSPUB(JL)
        ZUVAVG(JL,2)=ZSPVB(JL)
     ENDDO
  ENDIF
  CALL CORSP(SPA3,SPD2D,ZUVAVG,ZDSPA3,ZDSPD2D,ZDSPA1)
  IF (YQ%LGP) THEN
    CALL CORGFL(YQ,ZDGFLGPQ)
  ENDIF
  IF (LELAM)  CALL EINTFAC(ZUVAVG,-1)
ELSEIF (LINCR) THEN
   CALL SUSPEC(SPA3,SPA2,ZSPA1,KFILE=3)
   IF (LFIX_DFI2) THEN
      IF (LSPRT) THEN
         IF (LELAM) THEN
            CALL ESPECRT(0)
         ELSE
            CALL SPECRT(0)
         ENDIF
      ENDIF
   ENDIF
   IF (LELAM) THEN
      DO JL=1,NFLEVL
         ZUVAVG(JL,1)=ZSPUB(JL)
         ZUVAVG(JL,2)=ZSPVB(JL)
      ENDDO
   ENDIF
   CALL CORSP(SPA3,SPD2D,ZUVAVG,ZDSPA3,ZDSPD2D,ZDSPA1)
   IF (YQ%LGP) THEN
      CALL COPGFL(YQ,ZDGFLGPQ)
   ENDIF
   IF (LELAM)  CALL EINTFAC(ZUVAVG,-1)
ELSE
   CALL COPSP(SPA3,SPD2D,ZUVAVG,ZDSPA3,ZDSPD2D,ZDSPA1)
   IF (LELAM)  CALL EINTFAC(ZUVAVG,-1)
ENDIF
IF (.NOT. LFIX_DFI2) THEN
   IF (LSPRT) THEN
      IF (LELAM) THEN
         CALL ESPECRT(0)
      ELSE
         CALL SPECRT(0)
      ENDIF
   ENDIF
ENDIF
IF (LBIAS .OR. IDFI /= 999) THEN
   NSTOP =0
   NSTOP2=0
   NSTAR2=0
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('DFI2',1,ZHOOK_HANDLE)
END SUBROUTINE DFI2
