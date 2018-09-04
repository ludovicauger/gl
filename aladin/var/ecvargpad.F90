SUBROUTINE ECVARGPAD(YDGEOMETRY,YDSPEC,YD_JB_STRUCT)

!**** *ECVARGPAD*
!****

!     Purpose:
!     --------
!       Grid-point part of change of variable, LAM.
!       *** ADJOINT ***

!**   Interface.
!     ----------
!     CALL ECVARGPAD

!     Method.
!     -------
!     Multiply by sigmab in gp space: deviations for the full variables

!     Externals.
!     ----------   

!     Author.
!     -------
!     Y. Michel, 28th April 2016.
 
!     Modifications.
!     --------------
!     Y. Michel, 15th June 2016: remove use of ETRANSDIR/INV_JB (AD)
!     Y. Michel. 15-03-2017. Use new buffer FCERENBUF rather than ANEBUF
!     A. Ambar, Feb-2018: CY46, Coherence with modified modules (FCEREN%BUF)
!     ------------------------------------------------------------------
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCVA   , ONLY : CVA_DATA
USE YOMLUN   , ONLY : NULOUT
USE YOMJG,    ONLY : TYPE_JB_STRUCT
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD, ALLOCATE_SPEC, DEALLOCATE_SPEC
!* ------------------------------------------------------------------
IMPLICIT NONE
TYPE(GEOMETRY), INTENT(IN)    :: YDGEOMETRY
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSPEC
TYPE(TYPE_JB_STRUCT), INTENT(IN) :: YD_JB_STRUCT
!* ------------------------------------------------------------------
REAL(KIND=JPRB), ALLOCATABLE :: ZGP3(:,:,:,:), ZGP2(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE  :: ZFCE(:,:)

REAL(KIND=JPRB) :: ZSP2R(CVA_DATA%NVA2D,YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM), ALLOCATABLE :: IVSETSC2(:)
INTEGER(KIND=JPIM) :: IBL,JKGLO,JLEV,JBLK,JJ,IM
INTEGER(KIND=JPIM) :: ISTC,IENDC,JROF
INTEGER(KIND=JPIM) :: IOFF_U,IOFF_V,IOFF_T,IOFF_Q,IOFF_SP
!* ------------------------------------------------------------------
#include "edir_transad.h"
#include "einv_transad.h"
!* ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ECVARGPAD',0,ZHOOK_HANDLE)
!* ------------------------------------------------------------------
ASSOCIATE(NFLSUR=>YDGEOMETRY%YRDIMV%NFLSUR, &
     & NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG, &
     & NSPEC2=>YDGEOMETRY%YRDIM%NSPEC2, NPROMA=>YDGEOMETRY%YRDIM%NPROMA, NRESOL=>YDGEOMETRY%YRDIM%NRESOL, &
     & NPSP=>YDGEOMETRY%YRMP%NPSP, NBSETLEV=>YDGEOMETRY%YRMP%NBSETLEV, NBSETSP=>YDGEOMETRY%YRMP%NBSETSP, &
     & NGPTOT=>YDGEOMETRY%YRGEM%NGPTOT, NGPBLKS=>YDGEOMETRY%YRDIM%NGPBLKS)
!  ------------------------------------------------------------------
!* Allocate
ALLOCATE(ZGP3(NPROMA,NFLEVG,CVA_DATA%NVA3D,NGPBLKS))
ALLOCATE(ZGP2(NPROMA,CVA_DATA%NVA2D,NGPBLKS))
ALLOCATE(ZFCE(NPROMA,YD_JB_STRUCT%JB_DATA%NOFCEF))
ZFCE(:,:)=1.0_JPRB
ALLOCATE(IVSETSC2(1))
IVSETSC2(1)=NBSETSP
!  ------------------------------------------------------------------
!     3. Direct spectral transform, including wind change of variable
!  ------------------------------------------------------------------
WRITE(NULOUT,*) 'ECVARGPAD:: Direct spectral transform, including wind change of var'
ZGP3=0.0_JPRB
ZGP2=0.0_JPRB
ZSP2R=0.0_JPRB
IF (NPSP==1) THEN
   DO IM=1,NSPEC2
      ZSP2R(:,IM)=YDSPEC%SP2D(IM,:)
   ENDDO
ENDIF
!* Change of wind variable
CALL EDIR_TRANSAD(PSPVOR=YDSPEC%VOR,PSPDIV=YDSPEC%DIV,&
     & PSPSC3A=YDSPEC%SP3D(:,:,3:4),PSPSC2=ZSP2R,&
     & KPROMA=NPROMA,KRESOL=NRESOL,KVSETUV=NBSETLEV,KVSETSC3A=NBSETLEV,KVSETSC2=IVSETSC2,&
     & PGP3A=ZGP3(:,:,3:4,:),PGP2=ZGP2,PGPUV=ZGP3(:,:,1:2,:),&
     & PMEANU=YDSPEC%SP1D(:,1),PMEANV=YDSPEC%SP1D(:,2))
!  ------------------------------------------------------------------
!     2. Multiplication by sigmab deviations (stored in ANEBUF)
!  ------------------------------------------------------------------
WRITE(NULOUT,*) 'ECVARGPAD:: Multiplication by sigmab deviations'
!* apply deviations of sigmabs
MESSP_LOOP: DO JKGLO=1,NGPTOT,NPROMA
   ISTC=1
   IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
   IBL=(JKGLO-1)/NPROMA+1
   ! READ in the buffer
   ZFCE=YD_JB_STRUCT%JB_DATA%FCEREN%BUF(:,:,1+(JKGLO-1)/YDGEOMETRY%YRDIM%NPROMA)
   !* u,v,t,q
   IOFF_U = YD_JB_STRUCT%SPJB_VARS_INFO(1)%IPTFCE-1
   IOFF_V = YD_JB_STRUCT%SPJB_VARS_INFO(2)%IPTFCE-1
   IOFF_T = YD_JB_STRUCT%SPJB_VARS_INFO(3)%IPTFCE-1
   IOFF_Q = YD_JB_STRUCT%SPJB_VARS_INFO(5)%IPTFCE-1
   DO JLEV=1,NFLEVG
      DO JROF=ISTC,IENDC
         IF (YD_JB_STRUCT%CONFIG%LJBSIGB_UV) THEN
            ZGP3(JROF,JLEV,1,IBL)=ZGP3(JROF,JLEV,1,IBL)*ZFCE(JROF,JLEV+IOFF_U)
            ZGP3(JROF,JLEV,2,IBL)=ZGP3(JROF,JLEV,2,IBL)*ZFCE(JROF,JLEV+IOFF_V)
         ENDIF
         ZGP3(JROF,JLEV,3,IBL)=ZGP3(JROF,JLEV,3,IBL)*ZFCE(JROF,JLEV+IOFF_T)
         ZGP3(JROF,JLEV,4,IBL)=ZGP3(JROF,JLEV,4,IBL)*ZFCE(JROF,JLEV+IOFF_Q)
      ENDDO
   ENDDO
   !* sp
   IOFF_SP  = YD_JB_STRUCT%SPJB_VARS_INFO(4)%IPTFCE-1
   DO JROF=ISTC,IENDC
      ZGP2(JROF,1,IBL)=ZGP2(JROF,1,IBL)*ZFCE(JROF,1+IOFF_SP)
   ENDDO
ENDDO MESSP_LOOP
!  ------------------------------------------------------------------
!     1. Inverse spectral transform, including change of wind variable
!  ------------------------------------------------------------------
WRITE(NULOUT,*) 'ECVARGPAD:: Inverse spectral transform'
CALL EINV_TRANSAD(PSPVOR=YDSPEC%VOR,PSPDIV=YDSPEC%DIV,&
     & PSPSC3A=YDSPEC%SP3D(:,:,3:4),PSPSC2=ZSP2R,&
     & KPROMA=NPROMA,KRESOL=NRESOL,KVSETUV=NBSETLEV,KVSETSC3A=NBSETLEV,KVSETSC2=IVSETSC2,&
     & PGP3A=ZGP3(:,:,3:4,:),PGP2=ZGP2,PGPUV=ZGP3(:,:,1:2,:),&
     & PMEANU=YDSPEC%SP1D(:,1),PMEANV=YDSPEC%SP1D(:,2))
IF (NPSP==1) THEN
   DO IM=1,NSPEC2
      YDSPEC%SP2D(IM,:)=ZSP2R(:,IM)
   ENDDO
ENDIF
!  ------------------------------------------------------------------
!* Deallocate
DEALLOCATE(ZGP2)
DEALLOCATE(ZGP3)
DEALLOCATE(ZFCE)
!* ------------------------------------------------------------------
END ASSOCIATE
!* ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ECVARGPAD',1,ZHOOK_HANDLE)
!* ------------------------------------------------------------------

END SUBROUTINE ECVARGPAD
