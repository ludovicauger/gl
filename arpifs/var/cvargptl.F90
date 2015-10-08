SUBROUTINE CVARGPTL(YDGEOMETRY,CDSELECT,KSCALE,YD_JB_STRUCT,PSP3,PSP2,PSP1,PGP3,PGP2)

!     Purpose:
!     --------
!       Grid-point part of change of variable.
!       This subroutine replaces calls to STEPOTL('0AA00GAG0')
!       and STEPOTL('0AA00XAG0'). This makes the Jb code more
!       modular and independent of model arrays (SPA3, GPPBUF...).
 
!     Author.
!     -------
!       L. Isaksen
 
!     Modifications.
!     --------------
!       28-06-04: Original
!       23-05-05: C. Fischer  add Aladin transforms (bi-Fourier)
!       31-01-08: M. Fisher   Optionally return the gridpoint fields
!       01-08-07: R. El Ouaraini: add news arguments in ejgnrgg and ejgnrggi routines
!                                (for new humidity control variable purpose)
!       06-02-08: B. Strajnar: remove first argument of ejgnrgg and ejgnrggi routines 
!       20-10-08: E. Holm     Move gridpoint change of variable from
!                             jgnr* in here to the new jbchvar* called
!                             in cvar3*. Move transformation to/from Jb 
!                             vertical coordinate here from cvar3*
!                             and perform together with fcerror mult/div. 
!                             Removed not used option W.

!       26-05-09 A.Bogatchev: Activated calls to modified ejgnrgg ejgnrggi
!       28-09-12 V.Guidard    Dummy arguments PSP* now POINTER
!       15-Feb-2013 M.Fisher  CVA_DATA
!       O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCVA   , ONLY : CVA_DATA
USE YOMJG    , ONLY : TYPE_JB_STRUCT
USE YEMVARGP , ONLY : GVARGP
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LELAM

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDSELECT
INTEGER(KIND=JPIM),INTENT(IN)    :: KSCALE
TYPE(TYPE_JB_STRUCT), INTENT(IN) :: YD_JB_STRUCT
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP3(:,:,:)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP2(:,:)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP1(:,:)
REAL(KIND=JPRB)   ,INTENT(OUT), OPTIONAL :: PGP3(:,:,:)
REAL(KIND=JPRB)   ,INTENT(OUT), OPTIONAL :: PGP2(:,:,:)

REAL(KIND=JPRB), ALLOCATABLE :: ZGP3(:,:,:), ZGP2(:,:,:)
REAL(KIND=JPRB) :: ZSP2(YDGEOMETRY%YRDIM%NSPEC2,CVA_DATA%NVA2D)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: INGPBLKS
INTEGER(KIND=JPIM) :: ICEND,IBL,JKGLO,IGPTOT,IOFF
INTEGER(KIND=JPIM) :: IVOR, IDIV, IT, IQ,ISP 
INTEGER(KIND=JPIM) :: J

#include "abor1.intfb.h"
#include "transinv_wavelet.intfb.h"
#include "ejgnrgg.intfb.h"
#include "ejgnrggi.intfb.h"
#include "etransinv_jb.intfb.h"
#include "transdir_wavelet.intfb.h"
#include "etransdir_jb.intfb.h"
#include "jgnr.intfb.h"
#include "jgnri.intfb.h"
#include "jbvcoord_interpolate.intfb.h"
#include "vec2gpfe.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVARGPTL',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, NSPEC2=>YDDIM%NSPEC2, &
 & NFLEVG=>YDDIMV%NFLEVG, NFLEVL=>YDDIMV%NFLEVL, NFLSUR=>YDDIMV%NFLSUR, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & NPSP=>YDMP%NPSP)

!*       1. SETUP
!           -----

IF (KSCALE==0 .OR. .NOT.YD_JB_STRUCT%WJBCONF%LJBWAVELET) THEN
  IGPTOT = NGPTOT
ELSE
  IGPTOT = YD_JB_STRUCT%GRID_DEFINITION(KSCALE)%NGPTOT
ENDIF

INGPBLKS = (IGPTOT+NPROMA-1)/NPROMA

! positions for vor, div Q T and Ps in ZGP2 and ZGP3 arrays :
! IVOR, IDIV, IT, IQ and ISP needed for ALADIN

IVOR=1
IDIV=IVOR+NFLEVG
IT=IDIV+NFLEVG
IQ=IT+NFLEVG
ISP=1

ALLOCATE (ZGP3(NPROMA,NFLEVG*CVA_DATA%NVA3D,INGPBLKS))
ALLOCATE (ZGP2(NPROMA,CVA_DATA%NVA2D,INGPBLKS))

ZSP2(:,:)=0.0_JPRB
IF (NPSP==1) ZSP2(:,:)=PSP2(:,:)

IF (.NOT.LELAM) THEN
  CALL TRANSINV_WAVELET(YDGEOMETRY,KSCALE, PSP3, ZSP2, ZGP3, ZGP2, YD_JB_STRUCT)
ELSE
  CALL ETRANSINV_JB(YDGEOMETRY,KSCALE, PSP3, ZSP2, PSP1, ZGP3, ZGP2, YD_JB_STRUCT)
ENDIF


CALL GSTATS(1986,0)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKGLO,ICEND,IBL,IOFF)
DO JKGLO=1,NGPTOT,NPROMA
  ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  IOFF=JKGLO

!*       1. TRANSFORM TO CONTROL VARIABLE
!*          -----------------------------

!*       1.1 Division by forecast errors and vertical coordinate transform

  IF (CDSELECT == 'G') THEN
    IF (YD_JB_STRUCT%CONFIG%L_JBVCOORD) THEN
      CALL JBVCOORD_INTERPOLATE(YDGEOMETRY,'N',ICEND,JKGLO,ZGP3(1,1,IBL),ZGP2(1,1,IBL),YD_JB_STRUCT)
    ENDIF   
    IF (LELAM) THEN
!     CALL ABOR1('CVARGPTL: HUMIDITY ANALYSIS CHANGE - CONTACT E. HOLM')
      CALL EJGNRGG(YDGEOMETRY,ICEND,JKGLO,GVARGP(IOFF),&
       & ZGP3(1,IVOR,IBL),ZGP3(1,IDIV,IBL),ZGP3(1,IT,IBL),&
       & ZGP3(1,IQ,IBL),ZGP2(1,ISP,IBL),YD_JB_STRUCT)
    ELSE
      CALL JGNR(YDGEOMETRY,ICEND,JKGLO,ZGP3(1,1,IBL),ZGP2(1,1,IBL),YD_JB_STRUCT)
    ENDIF

!*       2. TRANSFORM BACK FROM CONTROL VARIABLE
!*          ------------------------------------

!*       2.1 Multiplication by forecast errors and vertical coordinate transform

  ELSEIF (CDSELECT == 'X') THEN
    IF (LELAM) THEN
!     CALL ABOR1('CVARGPTL: HUMIDITY ANALYSIS CHANGE - CONTACT E. HOLM')
      CALL EJGNRGGI(YDGEOMETRY,ICEND,JKGLO,GVARGP(IOFF),&
       & ZGP3(1,IVOR,IBL),ZGP3(1,IDIV,IBL),ZGP3(1,IT,IBL),&
       & ZGP3(1,IQ,IBL),ZGP2(1,ISP,IBL),YD_JB_STRUCT)
    ELSE
      CALL JGNRI(YDGEOMETRY,ICEND,JKGLO,ZGP3(1,1,IBL),ZGP2(1,1,IBL),YD_JB_STRUCT)
    ENDIF
    IF (YD_JB_STRUCT%CONFIG%L_JBVCOORD) THEN
      CALL JBVCOORD_INTERPOLATE(YDGEOMETRY,'M',ICEND,JKGLO,ZGP3(1,1,IBL),ZGP2(1,1,IBL),YD_JB_STRUCT)
    ENDIF   

!*       3. FCE SAMPLE GRID POINT STANDARD DEVIATION
!*          ----------------------------------------
 
  ELSEIF (CDSELECT=='S') THEN
    CALL VEC2GPFE(YDGEOMETRY,ICEND,JKGLO,ZGP3(1,1,IBL),ZGP2(1,1,IBL))

  ELSE
    WRITE (NULOUT,*) 'CVARGPTL: INVALID VALUE FOR CDSELECT: ',CDSELECT
    CALL ABOR1 ('CVARGPTL: INVALID VALUE FOR CDSELECT')
  ENDIF

ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1986,1)
IF (PRESENT(PGP3).AND.PRESENT(PGP2)) THEN
  CALL GSTATS(1461,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
  DO J=1,SIZE(ZGP3,2)
    PGP3(:,J,:) = ZGP3(:,J,:)
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1461,1)
  PGP2(:,:,:) = ZGP2(:,:,:)
ENDIF

IF (.NOT.LELAM) THEN
  CALL TRANSDIR_WAVELET(YDGEOMETRY,KSCALE, PSP3, ZSP2, ZGP3, ZGP2, YD_JB_STRUCT)
ELSE
  CALL ETRANSDIR_JB(YDGEOMETRY,KSCALE, PSP3, ZSP2, PSP1, ZGP3, ZGP2, YD_JB_STRUCT)
ENDIF

IF (NPSP==1) PSP2(:,:)=ZSP2(:,:)
DEALLOCATE (ZGP2)
DEALLOCATE (ZGP3)


END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CVARGPTL',1,ZHOOK_HANDLE)
END SUBROUTINE CVARGPTL
