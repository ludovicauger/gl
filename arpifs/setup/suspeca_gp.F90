SUBROUTINE SUSPECA_GP (YDGFL,YDGFL5,KFILE, LDATA, PSPVOR, PSPDIV, PSPT, PSPGFL, PSPSP, &
                     & PSPOR, PSPSPD, PSPSVD, PSPUB, PSPVB, LDINOR)  

!**** *SUSPECA_GP*  - Read dynamic fields in grid-point format

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO FRANCE*
!      Original : 11-09-2012

!     Modifications.
!     --------------
!      P. Marguinaud : 10-10-2013 : Cleaning
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      P. Marguinaud : 10-10-2014 : Use SUSPECA_FIXUP
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!------------------------------------------------------------------------

USE YOMGFL  , ONLY : TGFL
USE YOMGFL5 , ONLY : TGFL5
USE PARKIND1, ONLY : JPRB, JPIM
USE YOMHOOK, ONLY : LHOOK, DR_HOOK
USE YOMGEM,  ONLY : YRGEM
USE YOMDIM,  ONLY : YRDIM
USE YOMDIMV, ONLY : YRDIMV
USE YOMCT0,  ONLY : N3DINI, LELAM, LSUSPECA_GP_UV
USE YOMLUN,  ONLY : NULOUT
USE YOMMP0,  ONLY : NPRTRV, MYSETV
USE YOMMP,   ONLY : YRMP

USE IOSPECA_MOD, ONLY : IOSPECA_COUNT,          &
                      & NSPECACT_READ_GP,       &
                      & IOSPECA_CTX,            &
                      & IOSPECA_START,          &
                      & IOSPECA_FINISH,         &
                      & IOSPECA_SELECTD,        &
                      & IOSPECA_VSETOFF,        &
                      & IOSPECA_SELECTF,        &
                      & IOSPECA_FLDDESC_SP2GP,  &
                      & IOSPECA_UV2PFCF_GP,     &
                      & IOSPECA_PFCF2UV_GP 

USE IOFLDDESC_MOD, ONLY : IOFLDDESC

!------------------------------------------------------------------------

IMPLICIT NONE

TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(TGFL5), INTENT(INOUT) :: YDGFL5
INTEGER(KIND=JPIM),INTENT(IN)    :: KFILE 
LOGICAL           ,INTENT(OUT)   :: LDATA 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPVOR(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPDIV(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPT(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPGFL(:,:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSP(:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPOR(:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPSPD(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPSVD(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPUB(:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPVB(:) 
LOGICAL           ,INTENT(IN)    :: LDINOR 
!------------------------------------------------------------------------
#include "suspeca_fixup.intfb.h"
#include "dir_trans.h"
#include "edir_trans_px.intfb.h"
#include "rdfa2gp.intfb.h"

TYPE (IOFLDDESC), ALLOCATABLE :: YLFLDSC_SP (:), YLFLDSC_GP (:)
REAL (KIND=JPRB), ALLOCATABLE :: ZSPBUFL (:,:) 
REAL (KIND=JPRB), ALLOCATABLE :: ZGPBUFL (:,:,:) 
INTEGER (KIND=JPIM) :: IFLDSCH (NPRTRV), IVSETOFF (NPRTRV)
INTEGER (KIND=JPIM) :: IFLDSPG  ! Total number of fields
INTEGER (KIND=JPIM) :: IFLDSPL  ! Number of fields in this V-set
INTEGER (KIND=JPIM) :: IFLGPOFF ! Offset of requested fields in grid-point array
INTEGER (KIND=JPIM) :: IUGPOFF 
INTEGER (KIND=JPIM) :: IVGPOFF 

LOGICAL :: LLUV

TYPE (IOSPECA_CTX) :: YLIOSP

REAL (KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK ('SUSPECA_GP',0,ZHOOK_HANDLE)
ASSOCIATE(NRESOL=>YRDIM%NRESOL, NSPEC2=>YRDIM%NSPEC2, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NGPTOT=>YRGEM%NGPTOT, &
 & NBSETLEV=>YRMP%NBSETLEV)
!------------------------------------------------------------------------

LDATA = .TRUE.

IF (.NOT. LELAM) THEN
  WRITE (NULOUT, *) "SUSPECA_GP: LSUSPECA_GP_UV = ", LSUSPECA_GP_UV, &
  & " (READ U/V INSTEAD OF PHI/KHI) "
  LLUV = LSUSPECA_GP_UV
ELSE
  LLUV = .FALSE.
ENDIF

CALL IOSPECA_COUNT (NSPECACT_READ_GP, IFLDSPG, LDINOR=LDINOR, K3DINI=N3DINI)

IF (IFLDSPG > 0) THEN

  CALL IOSPECA_START(YDGFL,YDGFL5,NSPECACT_READ_GP, YLIOSP)

  ALLOCATE (YLFLDSC_SP (IFLDSPG), YLFLDSC_GP (IFLDSPG))

  CALL IOSPECA_SELECTD (NSPECACT_READ_GP, YLFLDSC_SP)

  CALL IOSPECA_VSETOFF (YLFLDSC_SP%IVSET, IFLDSCH, IVSETOFF)

  IFLDSPL = IFLDSCH (MYSETV)

  IF (LLUV) THEN
    IUGPOFF  = 0
    IVGPOFF  = NFLEVG
    IFLGPOFF = 2 * NFLEVG ! NFLEVG U 2D fields + NFLEVG V 2D fields
  ELSE
    IUGPOFF  = -1
    IVGPOFF  = -1
    IFLGPOFF = 0
  ENDIF

  ALLOCATE (ZSPBUFL (IFLDSPL, NSPEC2), ZGPBUFL (NGPTOT, IFLGPOFF + IFLDSPG, 1))

  CALL IOSPECA_FLDDESC_SP2GP (YLFLDSC_SP, YLFLDSC_GP)

  IF (LLUV) CALL IOSPECA_PFCF2UV_GP (YLFLDSC_SP, YLFLDSC_GP)
  
! Read grid-point data

  CALL RDFA2GP (IFLDSPG, ZGPBUFL (:,IFLGPOFF+1:IFLGPOFF+IFLDSPG,1), YLFLDSC_GP, KFILE=KFILE)

  IF (LLUV) THEN

! If U/V was read, then fill the beginning of ZGPBUFL to go back to VOR/DIV

    CALL IOSPECA_UV2PFCF_GP (YLFLDSC_GP, &
                           & PGPBUFLU=ZGPBUFL (1:NGPTOT,IUGPOFF+1:IUGPOFF+NFLEVG,1), &
                           & PGPBUFLV=ZGPBUFL (1:NGPTOT,IVGPOFF+1:IVGPOFF+NFLEVG,1), &
                           & PGPBUFL=ZGPBUFL (1:NGPTOT,IFLGPOFF+1:IFLGPOFF+IFLDSPG,1))

  ENDIF


! Grid-point to spectral

  IF (LELAM) THEN

    CALL EDIR_TRANS_PX (PSPSCALAR=ZSPBUFL,             &
                      & KVSETSC=YLFLDSC_SP%IVSET,      &
                      & KRESOL=NRESOL, KPROMA=NGPTOT, PGP=ZGPBUFL)

  ELSEIF (LLUV) THEN

    CALL DIR_TRANS (PSPVOR=PSPVOR, PSPDIV=PSPDIV, KVSETUV=NBSETLEV, &
                  & PSPSCALAR=ZSPBUFL, KVSETSC=YLFLDSC_SP%IVSET,    &
                  & KRESOL=NRESOL, KPROMA=NGPTOT, PGP=ZGPBUFL)

  ELSE

    CALL DIR_TRANS (PSPSCALAR=ZSPBUFL, KVSETSC=YLFLDSC_SP%IVSET,  &
                  & KRESOL=NRESOL, KPROMA=NGPTOT, PGP=ZGPBUFL)

  ENDIF

! Fill model variables
  CALL IOSPECA_SELECTF (NSPECACT_READ_GP, YLIOSP, IFLDSPL,               &
                      & IVSETOFF (MYSETV), 0_JPIM, YLFLDSC_SP, ZSPBUFL,  &
                      & PSPVOR=PSPVOR, PSPDIV=PSPDIV, PSPT=PSPT,         &
                      & PSPGFL=PSPGFL, PSPSP=PSPSP, PSPOR=PSPOR,         &
                      & PSPSPD=PSPSPD, PSPSVD=PSPSVD)


  DEALLOCATE (ZGPBUFL, ZSPBUFL, YLFLDSC_SP, YLFLDSC_GP)


  CALL IOSPECA_FINISH (NSPECACT_READ_GP, YLIOSP,     &
                     & PSPVOR=PSPVOR, PSPDIV=PSPDIV, &
                     & PSPUB=PSPUB, PSPVB=PSPVB)

ENDIF

CALL SUSPECA_FIXUP (KFILE, PSPGFL, PSPSP)

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK ('SUSPECA_GP',1,ZHOOK_HANDLE)
END SUBROUTINE SUSPECA_GP

