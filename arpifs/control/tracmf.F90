#ifdef RS6K
@PROCESS NOCHECK
#endif

SUBROUTINE TRACMF( PGMVS, PGMVT1S, PGFL, PGFLT1)
!
!     Purpose.   Correct global mass of gfl of tracer after SL Advection 
!     --------   
!
!*   Interface.
!     ----------
!
!        *CALL* *TRACMF (PGMVS,PGMVT1S, PGFLT, PGFLT1)
!
!     Explicit arguments :
!        --------------------
!
!
!!     INPUT:
!     -------------
!        PGMVS       : surface GMV variables at t and t-dt.
!        PGMVS       : surface GMV variables at t +dt 
!        PGFL       : GFL variables buffer t0 t1
!
!     OUTPUT:
!     -------
!        PGFLT1       : GFL variables buffer t + dt
!
!        Implicit arguments :  None.
!        --------------------
!
!     Method.
!     -------
!     - proportional mass fix 
!     - additive mass fix according to different diagnistics 
!        horizontal laplace, vertical laplace and absolute gradient
!     Externals.   See includes below.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Johannes Flemming   *ECMWF*

! Modifications
! -------------
!   M. Diamantakis  01-12-2012 LTRCMFIX_PS moved to module YOM_YGFL
!   T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!--------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCHEM  , ONLY : YRCHEM
USE YOM_YGFL , ONLY : YGFL
USE YOMGMV   , ONLY : YRGMV
USE YOMGEM   , ONLY : YRGEM
USE YOMGSGEOM, ONLY : YRGSGEOM_NB  
USE YOMVERT  , ONLY : YRVAB 
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMLAP   , ONLY : YRLAP
USE YOMCST   , ONLY : RG
USE MPL_MODULE,ONLY : MPL_ALLREDUCE


IMPLICIT NONE

! arguments

REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMVS(YRDIM%NPROMA,YRGMV%NDIMGMVS,YRDIM%NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMVT1S(YRDIM%NPROMA,YRGMV%YT1%NDIMS,YRDIM%NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NDIM,YRDIM%NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLT1(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NDIM1,YRDIM%NGPBLKS) 

! Local variables

INTEGER(KIND=JPIM) :: IST, IEND, JLEV , JGFL
REAL(KIND=JPRB) :: ZPRE9(YRDIM%NPROMA,0:YRDIMV%NFLEVG),ZPRE1(YRDIM%NPROMA,0:YRDIMV%NFLEVG)

REAL(KIND=JPRB) :: ZSPT1(YRDIM%NPROMA),ZSPT9(YRDIM%NPROMA)

REAL(KIND=JPRB) :: ZFIELD3DT1(YRDIM%NPROMA,YRDIMV%NFLEVG),ZFIELD3DT0(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZFIELD2DT1(YRDIM%NPROMA,0:YRDIMV%NFLEVG),ZFIELD2DT0(YRDIM%NPROMA,0:YRDIMV%NFLEVG)

REAL(KIND=JPRB) :: ZFIELD1D(YRDIM%NPROMA,2,YRDIM%NGPBLKS), ZNORMS(3,2)
REAL(KIND=JPRB) :: ZBETA(YRDIM%NPROMA,YRDIMV%NFLEVG,YRDIM%NGPBLKS), ZBETA_SUM(1) 

INTEGER(KIND=JPIM) :: IBL,ICEND,JKGLO,JROF

INTEGER(KIND=JPIM) :: JLEV1, JLEV2, JL, JSP, IGFLC
REAL(KIND=JPRB)    :: ZMASSD, ZMASSCOR, ZSCALE 
REAL(KIND=JPRB)    :: ZPRES1(YRDIM%NPROMA,0:YRDIMV%NFLEVG,YRDIM%NGPBLKS)
REAL(KIND=JPRB)    :: ZPRES9(YRDIM%NPROMA,0:YRDIMV%NFLEVG,YRDIM%NGPBLKS) 
REAL(KIND=JPRB)    :: ZSP(YRDIMV%NFLSUR,YRDIM%NSPEC2)
REAL(KIND=JPRB)    :: ZGP(YRGEM%NGPTOT,YRDIMV%NFLEVG)
REAL(KIND=JPRB)    :: ZPRE1DT(YRDIM%NPROMA,2,YRDIM%NGPBLKS), ZPRENORMS(3,2), ZPSCOR


REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "dist_grid.h"
#include "gath_grid.h"

#include "gpnorm1.intfb.h"
#include "gppwc.intfb.h"
#include "gphpre.intfb.h"

#include "speree.intfb.h"
#include "reespe.intfb.h"

ASSOCIATE(NSPEC2=>YRDIM%NSPEC2, NPROMA=>YRDIM%NPROMA, NGPBLKS=>YRDIM%NGPBLKS, &
 & YPH9=>YRGMV%YPH9, YT1=>YRGMV%YT1, &
 & NGPTOT=>YRGEM%NGPTOT, &
 & YCOMP=>YGFL%YCOMP, LTRCMFIX_PS=>YGFL%LTRCMFIX_PS, &
 & NFLSUR=>YRDIMV%NFLSUR, NFLEVG=>YRDIMV%NFLEVG, &
 & LTRCMFA_LAP=>YRCHEM%LTRCMFA_LAP, LCHEM_DIA=>YRCHEM%LCHEM_DIA, &
 & SMASSCOR=>YRCHEM%SMASSCOR, LTRCMFA_DIF=>YRCHEM%LTRCMFA_DIF, &
 & LTRCMFA_VER=>YRCHEM%LTRCMFA_VER, LTRCMFP=>YRCHEM%LTRCMFP)
IF (LHOOK) CALL DR_HOOK('TRACMF',0,ZHOOK_HANDLE)

!! mass fixer type
!LTRCMFP=.TRUE.  ! proportional 
!LTRCMFA_LAP=.FALSE.  ! additive based on hor. Laplace
!LTRCMFA_VER=.FALSE.  ! additive based on vert. Lapace
!LTRCMFA_DIF=.FALSE.   ! additiva based on abs gradient

SMASSCOR(:)=0.0_JPRB
IGFLC=0

! calculate pressure on interface for t & t + 1
DO JKGLO=1,NGPTOT,NPROMA
     ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
     IBL=(JKGLO-1)/NPROMA+1
     IST=1
     IEND=ICEND
! caluclation of the pressures  
  DO JROF=IST,IEND
        ZSPT9(JROF)=PGMVS(JROF,YPH9%MSP,IBL)
        ZPRE9 (JROF,NFLEVG) = EXP(ZSPT9(JROF))
        ZSPT1(JROF)=PGMVT1S(JROF,YT1%MSP,IBL)
        ZPRE1 (JROF,NFLEVG) = EXP(ZSPT1(JROF))
        ZPRE1DT(JROF,1,IBL)=ZPRE9(JROF,NFLEVG)
        ZPRE1DT(JROF,2,IBL)=ZPRE1(JROF,NFLEVG)
   ENDDO

   CALL GPHPRE(NPROMA,NFLEVG,IST,IEND,YRVAB,ZPRE9)
   CALL GPHPRE(NPROMA,NFLEVG,IST,IEND,YRVAB,ZPRE1)

   DO JLEV=0,NFLEVG
     DO JROF=IST,IEND
       ZPRES9(JROF,JLEV,IBL) = ZPRE9(JROF,JLEV)
       ZPRES1(JROF,JLEV,IBL) = ZPRE1(JROF,JLEV)
     ENDDO
  ENDDO 
ENDDO

! change surface pressure for t+1 to match integral  
IF (LTRCMFIX_PS ) THEN 
! mean surface pressure global fixer
! is it better to use the mass of the t=0 or from the start of the forecast
   CALL GPNORM1(ZPRE1DT,2,.FALSE.,PNORMS=ZPRENORMS)
   ZPSCOR=ZPRENORMS(1,1)/ZPRENORMS(1,2)

! re-calculate pressure for mass calculation at t + 1 
  DO JKGLO=1,NGPTOT,NPROMA
     ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
     IBL=(JKGLO-1)/NPROMA+1
     IST=1
     IEND=ICEND
      DO JROF=IST,IEND
        ZSPT1(JROF)=PGMVT1S(JROF,YT1%MSP,IBL)  
        ZPRE1 (JROF,NFLEVG) = EXP(ZSPT1(JROF)) * ZPSCOR
      ENDDO

      CALL GPHPRE(NPROMA,NFLEVG,IST,IEND,YRVAB,ZPRE1)
      DO JLEV=0,NFLEVG
        DO JROF=IST,IEND
          ZPRES1(JROF,JLEV,IBL) = ZPRE1(JROF,JLEV)
        ENDDO
      ENDDO
   ENDDO
ENDIF
! end pressure fix         

! FIELD3DT0 AND FIELD3DT1 ARE RESP. THE FIELDS BEFORE AND AFTER ADVECTION
DO JGFL=1,YGFL%NUMFLDS

! apply correction if flag is set 
  IF ( YCOMP(JGFL)%LMASSFIX .AND. YCOMP(JGFL)%LADV ) THEN
! calculate total mass befoe and after advection
    DO JKGLO=1,NGPTOT,NPROMA
      ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
      IBL=(JKGLO-1)/NPROMA+1
      IST=1
      IEND=ICEND
      DO JLEV=1,NFLEVG
        DO JROF=IST,IEND
          ZFIELD3DT0(JROF,JLEV)=PGFL(JROF,JLEV,YCOMP(JGFL)%MP,IBL)
          ZFIELD3DT1(JROF,JLEV)=PGFLT1(JROF,JLEV,YCOMP(JGFL)%MP1,IBL)
          ZPRE9 (JROF,JLEV) =  ZPRES9(JROF,JLEV,IBL) 
          ZPRE1 (JROF,JLEV) =  ZPRES1(JROF,JLEV,IBL)
        ENDDO
      ENDDO

      CALL GPPWC(NPROMA,IST,IEND,NFLEVG,ZFIELD2DT0,ZFIELD3DT0,ZPRE9)
      CALL GPPWC(NPROMA,IST,IEND,NFLEVG,ZFIELD2DT1,ZFIELD3DT1,ZPRE1)

      DO JROF=IST,IEND
        ZFIELD1D(JROF,1,IBL)=ZFIELD2DT0(JROF,NFLEVG)
        ZFIELD1D(JROF,2,IBL)=ZFIELD2DT1(JROF,NFLEVG)
      ENDDO
   ENDDO 

! norms are broadcast already if PNORMS=ZNORMS specified
     CALL GPNORM1(ZFIELD1D,2,.FALSE.,PNORMS=ZNORMS)
    
     ZMASSCOR = (ZNORMS(1,1)-ZNORMS(1,2))  
    
    IF (LCHEM_DIA) THEN
      IGFLC=IGFLC+1 
 !  store mass change for budget in CHEM_massdia - note that is still kg/m2
      SMASSCOR(IGFLC) = ZMASSCOR  
    ENDIF

! Calculate corrected Concentrations PGFLT1    

!  global proportional mass fixer 
    IF ( LTRCMFP ) THEN
      IF( ZNORMS(1,2) > 0.0_JPRB) THEN 
        ZSCALE= ZNORMS(1,1)/ZNORMS(1,2) 
        DO JKGLO=1,NGPTOT,NPROMA
          ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
          IBL=(JKGLO-1)/NPROMA+1
          IST=1
          IEND=ICEND
          DO JLEV=1,NFLEVG
            DO JROF=IST,IEND
              PGFLT1(JROF,JLEV,YCOMP(JGFL)%MP1,IBL)=PGFLT1(JROF,JLEV,YCOMP(JGFL)%MP1,IBL) * ZSCALE 
            ENDDO
          ENDDO   
        ENDDO
      ENDIF

!    local additive mass fixer based on error measure ZBETA  
!   ( LTRCMFA_DIF .OR. LTRCMFA_LAP .OR. LTRCMFA_VER ) 
   ELSE 

! calculation of weight zbeta for the additive MF
   ZBETA_SUM(1)=0.0_JPRB

! MF based on square of laplace
    IF ( LTRCMFA_LAP ) THEN
      DO JKGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
        IBL=(JKGLO-1)/NPROMA+1
        IST=1
        IEND=ICEND
        DO JLEV=1,NFLEVG
          DO JROF=IST,IEND
            ZGP(JROF+JKGLO-1,JLEV) = PGFLT1(JROF,JLEV,YCOMP(JGFL)%MP1,IBL)
          ENDDO
        ENDDO
       ENDDO   

! calculate horizontal laplace
! for efficency this should be done for all species at once i.e. for NFLEVG*NCHEM
       CALL REESPE(NFLSUR,NFLEVG,ZSP,ZGP)

! calculate horizontal laplacian in spectral space
       DO JSP=1,NSPEC2
         DO JL=1,NFLSUR
           ZSP(JL,JSP) = YRLAP%RLAPDI( YRLAP%NVALUE(JSP) ) *  ZSP(JL,JSP) 
         ENDDO
      ENDDO
! transfer in gp space
      CALL SPEREE(NFLSUR,NFLEVG,ZSP,ZGP)

! calculate beta - without weight  
      DO JKGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
        IBL=(JKGLO-1)/NPROMA+1
        IST=1
        IEND=ICEND
         DO JLEV=1,NFLEVG
              DO JROF=IST,IEND
                ZBETA(JROF,JLEV,IBL) = ZGP(JROF+JKGLO-1,JLEV) * ZGP(JROF+JKGLO-1,JLEV) 
              ENDDO
           ENDDO
        ENDDO

! zsed on abs(gradient)
     ELSEIF ( LTRCMFA_DIF ) THEN     
       DO JKGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
        IBL=(JKGLO-1)/NPROMA+1
        IST=1
        IEND=ICEND
! set error measure ZBETA 
           DO JLEV=1,NFLEVG
              DO JROF=IST,IEND
! define ZBETA: difference between t and t+1 is used as a measure for "error"
                ZBETA(JROF,JLEV,IBL) = ABS(PGFL(JROF,JLEV,YCOMP(JGFL)%MP,IBL) - PGFLT1(JROF,JLEV,YCOMP(JGFL)%MP1,IBL))
              ENDDO
           ENDDO
         ENDDO   
! vertical 
      ELSEIF ( LTRCMFA_VER ) THEN     
        DO JKGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
        IBL=(JKGLO-1)/NPROMA+1
        IST=1
        IEND=ICEND
! set error measure ZBETA 
         DO JLEV=1,NFLEVG
           JLEV1 = MAX(JLEV-1,1)
           JLEV2 = MiN(JLEV+1,NFLEVG)
           DO JROF=IST,IEND
! define ZBETA: vertical laplacian square
             ZBETA(JROF,JLEV,IBL) =  ( PGFLT1(JROF,JLEV1,YCOMP(JGFL)%MP1,IBL) - 2.0_JPRB * PGFLT1(JROF,JLEV,YCOMP(JGFL)%MP1,IBL) & 
         &      +  PGFLT1(JROF,JLEV2,YCOMP(JGFL)%MP1,IBL)) / &
         &      ( (ZPRES9(JROF,JLEV-1,IBL) -  ZPRES9(JROF,JLEV,IBL)) * (ZPRES9(JROF,JLEV-1,IBL) -  ZPRES9(JROF,JLEV,IBL))    ) 
                ZBETA(JROF,JLEV,IBL) = ZBETA(JROF,JLEV,IBL) * ZBETA(JROF,JLEV,IBL) 
              ENDDO
            ENDDO
         ENDDO   
      ENDIF

! scale zbeta with grid box volume and sum up for norm
       DO JKGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
        IBL=(JKGLO-1)/NPROMA+1
        IST=1
        IEND=ICEND
! set error measure ZBETA 
           DO JLEV=1,NFLEVG
              DO JROF=IST,IEND
! account for gird box size
                ZBETA(JROF,JLEV,IBL) = ZBETA(JROF,JLEV,IBL)  * ABS (  YRGSGEOM_NB%GAW(JKGLO-1+JROF) & 
 &              * (ZPRES9(JROF,JLEV,IBL) -  ZPRES9(JROF,JLEV-1,IBL)) ) 
                ZBETA_SUM(1) = ZBETA_SUM(1) +  ZBETA(JROF,JLEV,IBL) 
              ENDDO
           ENDDO
         ENDDO   
! gather global sum  
!    this might be costly , try to have two loops over NCHEM and stor array of ZBETA_SUM(NCHEM)   
       CALL MPL_ALLREDUCE( ZBETA_SUM,'sum',LDREPROD=.FALSE.,CDSTRING='TRACMF')    

       IF (  ZBETA_SUM(1) > 0.0_JPRB ) THEN

        DO JKGLO=1,NGPTOT,NPROMA
          ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
          IBL=(JKGLO-1)/NPROMA+1
          IST=1
          IEND=ICEND
            DO JLEV=1,NFLEVG
              DO JROF=IST,IEND
               ! air mass density in kg/m2 
               ZMASSD = (( ZPRES9(JROF,JLEV,IBL) - ZPRES9(JROF,JLEV-1,IBL)) / RG ) *  YRGSGEOM_NB%GAW(JKGLO-1+JROF)  
               PGFLT1(JROF,JLEV,YCOMP(JGFL)%MP1,IBL) = PGFLT1(JROF,JLEV,YCOMP(JGFL)%MP1,IBL) + & 
 &                           ( ZBETA(JROF,JLEV,IBL) / ZBETA_SUM(1)) * ZMASSCOR / ZMASSD 

              ENDDO
            ENDDO 
          ENDDO

        ENDIF 

      ENDIF ! additiv mass fixer
  ENDIF     ! LMASSFIX 
 
ENDDO ! loop JGFL

!* END PART FOR TRACER MASS FIXER

IF (LHOOK) CALL DR_HOOK('TRACMF',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE TRACMF
