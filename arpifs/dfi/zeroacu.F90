SUBROUTINE ZEROACU(PSPA3,PSPD2D,PSPA1,PGFLGPQ)

!**** *ZEROACU*  - Sets back accumulating arrays to zero

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* ZEROACU
!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------

!     Externals.
!     ----------
!          PSPA3...: spectral state vectors

!     Reference.
!     ----------

!     ARPEGE/ALADIN DOCUMENTATION

!     Author.
!     -------
!      Gabor Radnoti GMAP/MICECO
!      Original : 92-12-24

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : YRDIMF
USE YOMMP0   , ONLY : MYSETV
USE YOMMP    , ONLY : YRMP
USE YOMGEM   , ONLY : YRGEM
USE YOM_YGFL , ONLY : YGFL

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPA3(YRDIMV%NFLSUR,YRDIM%NSPEC2,YRDIMF%NS3D) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPD2D(YRDIM%NSPEC2,YRDIMF%NFD2D) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPA1(YRDIMV%NFLEVL,2) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JFD2, JFLS, JFRE, JLEV, JS3
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB),OPTIONAL,INTENT(OUT) :: PGFLGPQ(YRGEM%NGPTOT,YRDIMV%NFLEVG)
INTEGER(KIND=JPIM) :: JKGLO, IBL, IST, IEND, JROF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ZEROACU',0,ZHOOK_HANDLE)
ASSOCIATE(YQ=>YGFL%YQ, &
 & NPROMA=>YRDIM%NPROMA, NSPEC2=>YRDIM%NSPEC2, &
 & NFD2D=>YRDIMF%NFD2D, NS3D=>YRDIMF%NS3D, &
 & NFLEVG=>YRDIMV%NFLEVG, NFLEVL=>YRDIMV%NFLEVL, NFLSUR=>YRDIMV%NFLSUR, &
 & NGPTOT=>YRGEM%NGPTOT, &
 & NBSETSP=>YRMP%NBSETSP)
!     ------------------------------------------------------------------

!  Set arrays to zero
DO JLEV=1,NFLEVL
  PSPA1(JLEV,1)= 0.0_JPRB
  PSPA1(JLEV,2)= 0.0_JPRB
ENDDO

IF(MYSETV  ==  NBSETSP) THEN

  DO JFD2=1,NFD2D
    DO JFRE=1,NSPEC2
      PSPD2D(JFRE,JFD2)= 0.0_JPRB
    ENDDO
  ENDDO

ENDIF

DO JS3=1,NS3D
  DO JFRE=1,NSPEC2
    DO JFLS=1,NFLEVL
      PSPA3(JFLS,JFRE,JS3)= 0.0_JPRB
    ENDDO
  ENDDO
ENDDO
IF ( YQ%LGP ) THEN
   DO JKGLO=1,NGPTOT,NPROMA
      IBL=(JKGLO-1)/NPROMA+1
      IST=1
      IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
      DO JLEV=1,NFLEVG
         DO JROF=IST,IEND
            PGFLGPQ(JROF+JKGLO-1,JLEV)=0._JPRB
         ENDDO
      ENDDO
   ENDDO
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ZEROACU',1,ZHOOK_HANDLE)
END SUBROUTINE ZEROACU
