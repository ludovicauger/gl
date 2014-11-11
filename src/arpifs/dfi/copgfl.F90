SUBROUTINE COPGFL(YDGFL,PGFL)
!     PURPOSE :  Copy a specific PGFL field into gloabl GFL field
!     -------

!     INTERFACE :
!     ---------
!       *CALL* *COPGFL(YDGFL,PGFL)

!    Explicit arguments :
!       ------------------
!         PGFL :  input GFL array
!         YDGFL :  pointer to the specific target GFL structure


!       ------------------

!     EXTERNALS : None
!     ----------
 
!     REFERENCE : ARPEGE/ALADIN documentation
!     ---------

!     AUTHOR : L. Auger  *CNRM/GMAP*
!     ------
 
!     MODIFICATIONS :
!     L Auger 15 may 2011 : original


USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : NPROMA
USE YOMDIMV  , ONLY : NFLEVG
USE YOMGEM   , ONLY : NGPTOT
USE YOMGFL   , ONLY : GFL
USE TYPE_GFLS, ONLY : TYPE_GFL_COMP

IMPLICIT NONE

TYPE(TYPE_GFL_COMP), POINTER     :: YDGFL
REAL(KIND=JPRB)    , INTENT(IN)  :: PGFL(NGPTOT,NFLEVG)

REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: JROF,IST,IEND,JLEV,JKGLO,IBL

IF (LHOOK) CALL DR_HOOK('COPGFL',0,ZHOOK_HANDLE)

DO JKGLO=1,NGPTOT,NPROMA
   IBL=(JKGLO-1)/NPROMA+1
   IST=1
   IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
   DO JLEV=1,NFLEVG
      DO JROF=IST,IEND
         GFL(JROF,JLEV,YDGFL%MP,IBL)=PGFL(JROF+JKGLO-1,JLEV)
      ENDDO
   ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('COPGFL',1,ZHOOK_HANDLE)

END SUBROUTINE COPGFL

