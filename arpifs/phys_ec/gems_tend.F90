SUBROUTINE GEMS_TEND( KIDIA, KFDIA, KLEV, KLON, PTENGFL, PTENC)

!**   INTERFACE.
!     ----------
!          *GEMS_TEND* IS CALLED FROM *CALLPAR*.

! INPUTS:
!  -------

! INPUTS/OUTPUTS:
!---------------

!-----------------------------------------------------------------------

!     Externals.
!     ---------


!     Author
!    --------
!         2008-10-15, R. Engelen 

!     Modifications :
!    ----------------
!        A. Inness     28-Mar-2012  Changes for CHEM fields
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOM_YGFL , ONLY : NAERO, NGRG, NCHEM, &
 & YGHG, NGHG, YTRAC , NTRAC, YGFL, YGRG, YAERO, YCHEM
USE YOMLUN   , ONLY : NULOUT

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
REAL(KIND=JPRB), INTENT(INOUT)   :: PTENGFL(KLON,KLEV,YGFL%NDIM1)

! In the declaration below the INTENT attribute has been removed to comply 
! strict f95 standards. The attribute INTENT(INOUT) should be put back after all 
! compiler (especially NEC) support this extension. - R. El Khatib 04-Jun-2009
REAL(KIND=JPRB), POINTER :: PTENC(:,:,:)

INTEGER(KIND=JPIM) :: ITRC
INTEGER(KIND=JPIM) :: JK, JL, JEXT, JEXT1

LOGICAL   :: LLCHEM_DA 

REAL(KIND=JPRB) :: ZHOOK_HANDLE


!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GEMS_TEND',0,ZHOOK_HANDLE)

! chemistry for GRG  assimilation
LLCHEM_DA = ( NGRG > 0 .AND. NCHEM > 0 )

ITRC=0
DO JEXT=1,NGHG
  ITRC=ITRC+1 
  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      PTENGFL(JL,JK,YGHG(JEXT)%MP1)=PTENC(JL,JK,ITRC)
    ENDDO
  ENDDO
ENDDO
DO JEXT=1,NTRAC
  ITRC=ITRC+1
  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      PTENGFL(JL,JK,YTRAC(JEXT)%MP1)=PTENC(JL,JK,ITRC)
    ENDDO
  ENDDO
ENDDO
DO JEXT=1,NGRG
  ITRC=ITRC+1 
  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      PTENGFL(JL,JK,YGRG(JEXT)%MP1)=PTENC(JL,JK,ITRC)
    ENDDO
  ENDDO
ENDDO
DO JEXT=1,NAERO
  ITRC=ITRC+1 
  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      PTENGFL(JL,JK,YAERO(JEXT)%MP1)=PTENC(JL,JK,ITRC)
    ENDDO
  ENDDO
ENDDO
DO JEXT=1,NCHEM
  ITRC=ITRC+1 
  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      PTENGFL(JL,JK,YCHEM(JEXT)%MP1)=PTENC(JL,JK,ITRC)
    ENDDO
  ENDDO
! check for name in GRG and CHEM - use CHEM tendency for GRG in not coupled 
  IF (LLCHEM_DA) THEN
    DO JEXT1=1,NGRG
      IF ( TRIM(YCHEM(JEXT)%CNAME) ==  TRIM(YGRG(JEXT1)%CNAME) .OR. &
        & (TRIM(YCHEM(JEXT)%CNAME) == 'O3'   .AND. TRIM(YGRG(JEXT1)%CNAME) == 'GO3')   .OR. &
        & (TRIM(YCHEM(JEXT)%CNAME) == 'CH2O' .AND. TRIM(YGRG(JEXT1)%CNAME) == 'For') ) THEN
        WRITE(nulout,*) ' Tendency cp CHEM -> GRG ',  TRIM(YGRG(JEXT1)%CNAME) , TRIM(YCHEM(JEXT)%CNAME) 
        DO JK=1,KLEV
          DO JL=KIDIA,KFDIA
            PTENGFL(JL,JK,YGRG(JEXT1)%MP1) =  PTENGFL(JL,JK,YCHEM(JEXT)%MP1) 
          ENDDO
        ENDDO
      ENDIF
    ENDDO 
  ENDIF 

ENDDO



!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GEMS_TEND',1,ZHOOK_HANDLE)
END SUBROUTINE GEMS_TEND
