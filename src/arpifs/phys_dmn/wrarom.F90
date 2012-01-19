SUBROUTINE WRAROM(KUNIT,CDNOM,PIN,KLON,KLEN)


!  Ecriture d'une colonne, à l'intérieur du modèle 1D (SCUM/MUSC) pou AROME

! KLEN peut valoir NFLEV ou NFLEV+1 

!---------------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
!USE YOMLUN_IFSAUX  , ONLY : NULOUT
!---------------------------------------------------------------------------
IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON
INTEGER(KIND=JPIM),INTENT(IN)    :: KUNIT
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIN(KLON,KLEN) 
CHARACTER*(*)     ,INTENT(IN)    :: CDNOM
!---------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZOUT(KLEN)
INTEGER(KIND=JPIM) :: JLEN
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!---------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRAROM',0,ZHOOK_HANDLE)

DO JLEN=1,KLEN
   ZOUT(KLEN+1-JLEN)=PIN(1,JLEN)
ENDDO

call lfaecrr(KUNIT,CDNOM,ZOUT,KLEN)
IF (LHOOK) CALL DR_HOOK('WRAROM',1,ZHOOK_HANDLE)
!---------------------------------------------------------------------------
END SUBROUTINE WRAROM
