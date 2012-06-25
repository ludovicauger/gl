SUBROUTINE ETRANSCUB(PFPLA,PFPLO,KDLUX,KDGUX,PTLON,PTLA,KN,PRESLA,PRESLO)

!     Subroutine doing ALADIN domain displacement: translation to move
!     model hurricane centre to real hurricane centre.

!     This subroutine moves ALADIN domain by a X and Y dependent translation,
!     keeping boundaries unchanged.
!     Translation function is F(X,Y) = T*((AX3+BX2)*(CY3+DY2))**KN,
!     where T is the translation to apply to "model-forecast" hurricane centre,
!     in order its position coincidates with the actual hurricane centre.

!     (SOUS-PROGRAMME DE DEPLACEMENT DU DOMAINE ALADIN EN LAISSANT LES
!     BORD FIXES PAR UNE TRANSLATION DEPENDANT DE X ET DE Y, DE LA FORME
!     F(X,Y) = T*((AX3+BX2)*(CY3+DY2))**KN, T ETANT LA TRANSLATION
!     A APPLIQUER AU CENTRE DU CYCLONE VU PAR LE MODELE POUR QU'IL SOIT
!     CENTRE AU CENTRE DU CYCLONE REEL.
!     EN FAIT, ON TRANSLATE LA GRILLE DANS LE SENS INVERSE)

!     EXPLICIT ARGUMENTS :
!     --------------------

!     INPUT :
!     PFPLA, PFPLO    : Relative locations of input grid.
!     KDLUX, KDGUX    : Dimensions of PFPLO, PFPLA.
!     PTLON, PTLA     : Coordinates of hurricane seen by model in repere (C,i,j),
!                       where C is the center of real hurricane.
!     KN              : Contains the power "KN" of function F.

!     OUTPUT :
!     PRESLA, PRESLO  : Relative locations of output grid.

!     IMPLICIT ARGUMENTS :
!     --------------------

!     AUTHOR : ISABELLE SOULAN *METEO-FRANCE*
!     --------

!     MODIFICATIONS :
!     ---------------
!        990412 ORIGINAL
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY   : NULOUT

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUX 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFPLA(KDLUX,KDGUX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFPLO(KDLUX,KDGUX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTLON 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTLA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KN 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRESLA(KDLUX,KDGUX) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRESLO(KDLUX,KDGUX) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB), ALLOCATABLE :: ZJACOB(:,:)

INTEGER(KIND=JPIM) :: JLAT, JLON
REAL(KIND=JPRB) :: ZDTLO, ZDTLA, ZC1, ZC2, ZDELTALO, ZALO, ZBLO, ZCLO, ZDLO
REAL(KIND=JPRB) :: ZDELTALA, ZALA, ZBLA, ZCLA, ZDLA, ZLATNORM, ZLONNORM
REAL(KIND=JPRB) :: ZDLAT, ZDDLAT, ZDLON, ZDDLON
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ETRANSCUB',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!     PRELIMINARY CALCULATIONS

ZDTLO = PFPLO(KDLUX,1)-PFPLO(1,1)
ZDTLA = PFPLA(1,KDGUX)-PFPLA(1,1)

ZC1=ZDTLO/2.0_JPRB
ZC2=ZDTLA/2.0_JPRB

!     POLYNOMIAL COEFFICIENTS

ZDELTALO=((ZC1+PTLON)*(ZC1-PTLON))**2
ZALO=-(2.0_JPRB*PTLON)/ZDELTALO
ZBLO=-((ZC1**2)+3._JPRB*(PTLON**2))/ZDELTALO
ZCLO=0.0_JPRB
ZDLO=1.0_JPRB
ZDELTALA=((ZC2+PTLA)*(ZC2-PTLA))**2
ZALA=-(2.0_JPRB*PTLA)/ZDELTALA
ZBLA=-((ZC2**2)+3._JPRB*(PTLA**2))/ZDELTALA
ZCLA=0.0_JPRB
ZDLA=1.0_JPRB

!     INITIALISATIONS

PRESLA = PFPLA
PRESLO = PFPLO

!     TESTS ON TRANSLATION LENGTH

! Why 3.1?  because domain must have a size 6 times larger than
! translation length in order that cubic function has only one extremum.
IF (ZC1 <= (3.1_JPRB*ABS(PTLON))) THEN
  WRITE(NULOUT,*) 'PTLON too large compared to C1'
  WRITE(NULOUT,*) 'ZC1=',ZC1,'ZC2=',ZC2
  WRITE(NULOUT,*) 'PTLON=',PTLON,'PTLA=',PTLA
  WRITE(NULOUT,*) 'ABORTED TRANSLATION'
  IF (LHOOK) CALL DR_HOOK('ETRANSCUB',1,ZHOOK_HANDLE)
  RETURN
ENDIF
IF (ZC2 <= (3.1_JPRB*ABS(PTLA))) THEN
  WRITE(NULOUT,*) 'PTLA too large compared to C2'
  WRITE(NULOUT,*) 'ZC1=',ZC1,'ZC2=',ZC2
  WRITE(NULOUT,*) 'PTLON=',PTLON,'PTLA=',PTLA
  WRITE(NULOUT,*) 'ABORTED TRANSLATION'
  IF (LHOOK) CALL DR_HOOK('ETRANSCUB',1,ZHOOK_HANDLE)
  RETURN
ENDIF

!     NOT UNIFORM TRANSLATION ON ZONE C+I, AND
!     JACOBIAN CALCULATION (1+f'g*TLON+fg'*TLA)
!     -------------------------------------------

ALLOCATE(ZJACOB(KDLUX,KDGUX))
DO JLAT = 1, KDGUX
  DO JLON = 1, KDLUX
    ZLATNORM=PFPLA(JLON,JLAT)-PFPLA(1,1)-ZC2-PTLA
    ZLONNORM=PFPLO(JLON,JLAT)-PFPLO(1,1)-ZC1-PTLON
    ZDLAT=ZALA*(ZLATNORM**3)+ZBLA*(ZLATNORM**2)+ZCLA*ZLATNORM+ZDLA
    ZDDLAT=3._JPRB*ZALA*(ZLATNORM**2.)+2.0_JPRB*ZBLA*ZLATNORM+ZCLA
    ZDLON=ZALO*(ZLONNORM**3)+ZBLO*(ZLONNORM**2)+ZCLO*ZLONNORM+ZDLO
    ZDDLON=3._JPRB*ZALO*(ZLONNORM**2)+2.0_JPRB*ZBLO*ZLONNORM+ZCLO

    PRESLO(JLON,JLAT) = PFPLO(JLON,JLAT)+&
     & PTLON*(ZDLAT*ZDLON)**KN  
    PRESLA(JLON,JLAT) = PFPLA(JLON,JLAT)+&
     & PTLA*(ZDLAT*ZDLON)**KN  
    ZJACOB(JLON,JLAT)=1.0_JPRB+PTLON*ZDDLON*ZDLAT+&
     & PTLA*ZDDLAT*ZDLON  
  ENDDO
ENDDO

!     JACOBIAN TEST

IF (MINVAL(ZJACOB) <= 0.0_JPRB) THEN
  WRITE(NULOUT,*) 'JACOB=',MINVAL(ZJACOB)
  WRITE(NULOUT,*) 'JACOBIAN <=0 : STOP'
  WRITE(NULOUT,*) 'ABORTED TRANSLATION'
  PRESLO(:,:)=PFPLO(:,:)
  PRESLA(:,:)=PFPLA(:,:) 
ENDIF

DEALLOCATE(ZJACOB)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ETRANSCUB',1,ZHOOK_HANDLE)
END SUBROUTINE ETRANSCUB
