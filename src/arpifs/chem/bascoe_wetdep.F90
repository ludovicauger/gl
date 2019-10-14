SUBROUTINE BASCOE_WETDEP(YGFL,KIDIA,KFDIA,KLON,PTSTEP,PRSF1,PCONC)

!**   DESCRIPTION 
!   Extremely simple param for wet deposition in troposphere. 
! ----------------------------------------------------------------------
USE PARKIND1  ,    ONLY : JPIM,   JPRB
USE YOMHOOK   ,    ONLY : LHOOK,  DR_HOOK
USE BASCOE_MODULE, ONLY : IHCL,IHOCL,IHBR,IHNO3,IHOBR,IH2O2
USE YOM_YGFL ,     ONLY : TYPE_GFLD
IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------
TYPE(TYPE_GFLD)   ,INTENT(INOUT)   :: YGFL
INTEGER(KIND=JPIM),INTENT(IN)      :: KIDIA, KFDIA, KLON
REAL(KIND=JPRB),INTENT(IN)         :: PTSTEP
REAL(KIND=JPRB),INTENT(IN)         :: PRSF1(KLON)
REAL(KIND=JPRB),INTENT(INOUT)      :: PCONC(KLON,YGFL%NCHEM)


!-----------------------------------------------------------------------
!  Local variables
!-----------------------------------------------------------------------
REAL(KIND=JPRB),PARAMETER :: ZWASH_LOSS = 1./(6.*86400) ! 1/s, char time: 6days ! 

REAL(KIND=JPRB)    :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: JL
REAL(KIND=JPRB)    :: ZF_LOSS
LOGICAL            :: LLWDCIFS 

IF (LHOOK) CALL DR_HOOK('BASCOE_WETDEP',0,ZHOOK_HANDLE )
ASSOCIATE( YCHEM=>YGFL%YCHEM )
! Check if chemistry table already accounts for wet deposition:
! in that case we certainly shouldn't switch this on...
LLWDCIFS = (    YCHEM(IHCL)%HENRYA  > 0.0_JPRB&
         & .OR. YCHEM(IHOCL)%HENRYA > 0.0_JPRB&
         & .OR. YCHEM(IHBR)%HENRYA  > 0.0_JPRB&
         & .OR. YCHEM(IHNO3)%HENRYA > 0.0_JPRB&
         & .OR. YCHEM(IHOBR)%HENRYA > 0.0_JPRB&
         & .OR. YCHEM(IH2O2)%HENRYA > 0.0_JPRB ) 

IF ( LLWDCIFS)THEN
  IF (LHOOK) CALL DR_HOOK('BASCOE_WETDEP',1,ZHOOK_HANDLE )
  RETURN
ENDIF

DO JL=KIDIA,KFDIA
! ----------------------------------------------------------------------
!  Make sure we are at altitudes below 400hPa
! ----------------------------------------------------------------------
  IF ( PRSF1(JL) > 40000_JPRB ) THEN
      ZF_LOSS = EXP( -ZWASH_LOSS*PTSTEP )
      PCONC(JL,IHCL)  = ZF_LOSS * PCONC(JL,IHCL) 
      PCONC(JL,IHOCL) = ZF_LOSS * PCONC(JL,IHOCL) 
      PCONC(JL,IHBR)  = ZF_LOSS * PCONC(JL,IHBR) 
      PCONC(JL,IHNO3) = ZF_LOSS * PCONC(JL,IHNO3) 
      PCONC(JL,IHOBR) = ZF_LOSS * PCONC(JL,IHOBR) 
      PCONC(JL,IH2O2) = ZF_LOSS * PCONC(JL,IH2O2) 
  ENDIF
ENDDO  


END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('BASCOE_WETDEP',1,ZHOOK_HANDLE )
END SUBROUTINE BASCOE_WETDEP

