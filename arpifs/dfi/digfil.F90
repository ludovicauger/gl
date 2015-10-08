SUBROUTINE DIGFIL(YDGEOMETRY,YDGFL,KSTEP,KDIGLST,KSUB,PSPA3,PSPD2D,PSPA1,LDIAB,PGFLGP)

!     PURPOSE
!     -------
!      computation of digitally filtered initial fields within
!      time loop: step-by-step summing up accumulated DFI vectors

!     INTERFACE
!     ---------
!        *CALL* DIGFIL(...)*

!     EXPLICIT ARGUMENTS
!     ------------------
!        KSTEP: actual timestep
!        KDIGLST: number of integration steps in one direction
!        KSUB:
!        PSPA3...: current state
!        LDIAB: diabatic path

!     IMPLICIT ARGUMENTS : none
!     ------------------

!     EXTERNALS:
!     ----------

!     REFERENCE
!     ---------
!            ARPEGE/ALADIN documentation

!     AUTHOR
!     ------
!      Gabor Radnoti GMAP/MICECO
!      Original: 1992.12.24

!     MODIFICATIONS
!     -------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      P. Termonia 15-12-08 modifs for SSDFI
!      Y.Tremolet    27-Nov-2008 Jc-DFI for long windows
!      K. Yessad (Aug 2009): remove filters other than DOLFIL
!      S.Martinez (Sep 2011): check presence of arg PGFLGP before using it!
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGFL   , ONLY : TGFL
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMF  , ONLY : YRDIMF
USE YOM_YGFL , ONLY : YGFL
USE YOMCT0   , ONLY : LELAM
USE YOMDFI   , ONLY : NSTDFI, HWOPF, HWOPFA, HWF0, HWFA0
USE YOMVAR   , ONLY : LJCDFI
USE YOMJCDFI , ONLY : RACCSPA3, RACCSPA2, RACCSPA1, NSUBDFI, DFICHECK
USE YOMMP0   , ONLY : MYSETV
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=)

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGFL) , INTENT(INOUT) :: YDGFL
INTEGER(KIND=JPIM),INTENT(IN) :: KSTEP 
INTEGER(KIND=JPIM),INTENT(IN) :: KDIGLST 
INTEGER(KIND=JPIM),INTENT(IN) :: KSUB
REAL(KIND=JPRB)   ,INTENT(IN) :: PSPA3(YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2,YRDIMF%NS3D) 
REAL(KIND=JPRB)   ,INTENT(IN) :: PSPD2D(YDGEOMETRY%YRDIM%NSPEC2,YRDIMF%NFD2D) 
REAL(KIND=JPRB)   ,INTENT(IN) :: PSPA1(YDGEOMETRY%YRDIMV%NFLEVL,2)
LOGICAL           ,INTENT(IN) :: LDIAB 
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT)   :: PGFLGP(YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
!     ------------------------------------------------------------------
INTEGER(KIND=JPIM) :: J, JF, JK

INTEGER(KIND=JPIM) :: JLEV, JKGLO, IBL, IST, IEND, JROF

REAL(KIND=JPRB) :: ZH(YDGEOMETRY%YRDIM%NSPEC2), ZHAV

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('DIGFIL',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(YQ=>YGFL%YQ, &
 & NPROMA=>YDDIM%NPROMA, NSPEC2=>YDDIM%NSPEC2, &
 & NFD2D=>YRDIMF%NFD2D, NS3D=>YRDIMF%NS3D, &
 & NFLEVG=>YDDIMV%NFLEVG, NFLEVL=>YDDIMV%NFLEVL, NFLSUR=>YDDIMV%NFLSUR, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & GFL=>YDGFL%GFL, &
 & NBSETSP=>YDMP%NBSETSP)

!     ------------------------------------------------------------------

CALL GSTATS(1094,0)
IF (KSUB>NSUBDFI.OR.KSTEP>KDIGLST) CALL ABOR1('DIGFIL: Index error')

! Actual value of filter weights

IF (LDIAB) THEN
  DO J=1,NSPEC2
    ZH(J)=HWOPF(J,KDIGLST+1-KSTEP)
  ENDDO
  ZHAV=HWF0(KDIGLST+1-KSTEP)
ELSE
  DO J=1,NSPEC2
    ZH(J)=HWOPFA(J,KDIGLST+1-KSTEP)
  ENDDO
  ZHAV=HWFA0(KDIGLST+1-KSTEP)
ENDIF

IF (LJCDFI.AND.KSTEP==NSTDFI) THEN
  ! ky: valid at least for non-scale dependent DFI (constant ZH).
  !     I don't know what to put there for scale dependent DFI.
  DO J=1,NSPEC2
    ZH(J)=ZH(J)-1.0_JPRB
  ENDDO
  ZHAV=ZHAV-1.0_JPRB
ENDIF

! Sum up for spectral state vectors
IF (LELAM) THEN
  DO JF=1,2
    DO JK=1,NFLEVL
      RACCSPA1(JK,JF)=RACCSPA1(JK,JF)+ZHAV*PSPA1(JK,JF)
    ENDDO
  ENDDO
ENDIF

IF(MYSETV==NBSETSP) THEN
  DO JF=1,NFD2D
    DO J=1,NSPEC2
      RACCSPA2(J,JF,KSUB)=RACCSPA2(J,JF,KSUB)+ZH(J)*PSPD2D(J,JF)
    ENDDO
  ENDDO
ENDIF

DO JF=1,NS3D
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J,JK)
  DO J=1,NSPEC2
    DO JK=1,NFLEVL
      RACCSPA3(JK,J,JF,KSUB)=RACCSPA3(JK,J,JF,KSUB)+ZH(J)*PSPA3(JK,J,JF)
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ENDDO

IF ( PRESENT(PGFLGP) ) THEN
  IF ( YQ%LGP ) THEN
    DO JKGLO=1,NGPTOT,NPROMA
      IBL=(JKGLO-1)/NPROMA+1
      IST=1
      IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
      DO JLEV=1,NFLEVG
         DO JROF=IST,IEND
            PGFLGP(JROF+JKGLO-1,JLEV)=PGFLGP(JROF+JKGLO-1,JLEV)+ZHAV*GFL(JROF,JLEV,YQ%MP,IBL)
         ENDDO
      ENDDO
    ENDDO
  ENDIF
ENDIF

! ky: valid at least for non-scale dependent DFI (constant ZH; ZHAV=ZH).
!     I don't know what to put there for scale dependent DFI.
IF (LJCDFI) DFICHECK(KSUB)=DFICHECK(KSUB)+ZHAV

CALL GSTATS(1094,1)

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('DIGFIL',1,ZHOOK_HANDLE)
END SUBROUTINE DIGFIL
