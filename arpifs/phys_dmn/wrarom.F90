SUBROUTINE WRAROM(KUNIT,CDNOM,PIN,KLON,KLEN,KKB,KKE,KKL,LDFLUX)


!  Ecriture d'une colonne, à l'intérieur du modèle 1D (SCUM/MUSC) pour AROME
! Le nombre de niveaux reçus dans PIN dépend de la conf utilisée, l'ordre de ces
! niveaux également.
! Dans apl_arome, toutes les variables (sur niveaux flux ou sur niveau masse)
! ont le même nombre de niveaux. On utilise alors LDFLUX pour reconstruire un
! tableau avec les niveaux ordonnés comme dans ARP/IFS avec un niveau de plus
! pour les vriables sur les niveaux flux

!---------------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
!USE YOMLUN_IFSAUX  , ONLY : NULOUT
!---------------------------------------------------------------------------
IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: KKB !near groud physical array index
INTEGER(KIND=JPIM),INTENT(IN)    :: KKE !for variable on mass level: KKE is the uppest physical array index
                                        !for variable on flux level: KKE+KKL is the uppest physical array index
INTEGER(KIND=JPIM),INTENT(IN)    :: KKL !+1 if grid goes from ground to top, -1 otherwise
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN !nb of levels in PIN array
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON
INTEGER(KIND=JPIM),INTENT(IN)    :: KUNIT
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIN(KLON,KLEN) 
CHARACTER*(*)     ,INTENT(IN)    :: CDNOM
LOGICAL           ,INTENT(IN)    :: LDFLUX !True if variable is on flux level
!---------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZOUT(KLEN) ! over-dimensioned
REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: INBNIV ! number of levels to be saved
!---------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRAROM',0,ZHOOK_HANDLE)

IF (LDFLUX) THEN
  INBNIV=MAX(KKB,KKE+KKL)-MIN(KKB,KKE+KKL)+1
  ZOUT(1:INBNIV)=PIN(1, KKE+KKL:KKB:-KKL)
ELSE
  INBNIV=MAX(KKB,KKE)-MIN(KKB,KKE)+1
  ZOUT(1:INBNIV)=PIN(1, KKE:KKB:-KKL)
ENDIF

CALL LFAECRR(KUNIT,CDNOM,ZOUT(1:INBNIV),INBNIV)
IF (LHOOK) CALL DR_HOOK('WRAROM',1,ZHOOK_HANDLE)
!---------------------------------------------------------------------------
END SUBROUTINE WRAROM
