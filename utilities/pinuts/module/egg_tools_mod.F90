MODULE EGGX_TOOLS

! Version 2011.1108 by JD GRIL

!RJ #include "mykind.h"

USE PARKIND1, ONLY : JPIM, JPRB
USE CONSTANTES_STANDART, ONLY : RA, FPI, CDEGR, CGRAD, CRADN
USE NEW_TYPES, ONLY : FACAD, VALOUTEGGX, DELTA, EGGXVAR, XY_COORD, TRUNC
USE EGGANGLES, ONLY : LOLA, ANGLE_DOMAIN
USE EGGPACK, ONLY : NBPTS

IMPLICIT NONE

INTERFACE OUTEGGX
  MODULE PROCEDURE OUTEGGX_D, OUTEGGX_V, OUTEGGX_PG
END INTERFACE

CONTAINS

SUBROUTINE NEAREST_POINTS(IREP, EGG_P, DAOUEG, I_COORD, N_COORD, N_POINTS, O_UNIT)
INTEGER(KIND=JPIM), INTENT(OUT)                          :: IREP
TYPE(EGGXVAR), INTENT(IN)                                :: EGG_P
TYPE(VALOUTEGGX), INTENT(IN)                             :: DAOUEG
TYPE(LOLA), INTENT(IN)                                   :: I_COORD
TYPE(LOLA), INTENT(OUT)                                  :: N_COORD
TYPE(XY_COORD), INTENT(OUT)                              :: N_POINTS
CHARACTER(1_JPIM), INTENT(IN), OPTIONAL                  :: O_UNIT

CHARACTER(1_JPIM)                              :: TO_UNIT
INTEGER(KIND=JPIM), DIMENSION(1_JPIM:2_JPIM)   :: LOCMIN
REAL(KIND=JPRB), DIMENSION(:,:), ALLOCATABLE   :: TMP
REAL(KIND=JPRB)                                :: RTD2,TPI

IREP = 0_JPIM
TPI=FPI()
IF (PRESENT(O_UNIT)) THEN
  TO_UNIT=O_UNIT
ELSE
  TO_UNIT= CDEGR
END IF
SELECT CASE (TO_UNIT)
CASE (CRADN)
  RTD2 = 1.0_JPRB
CASE (CGRAD)
  RTD2 = 200.0_JPRB/TPI
CASE (CDEGR)
  RTD2 = 180.0_JPRB/TPI
CASE DEFAULT
  WRITE(*,*) 'INPUT AND OUTPUT NEAREST COORDONNATES MUST BE IN "R"ADIANS, "G"RADES, "D"EGREES (DEFAULT) - !!!'
  IREP = -1_JPIM
  STOP
END SELECT
ALLOCATE(TMP(EGG_P%INDICES%NDLUN:EGG_P%INDICES%NDLUX,EGG_P%INDICES%NDGUN:EGG_P%INDICES%NDGUX))
TMP  = ABS(DAOUEG%PGE(EGG_P%INDICES%NDLUN:EGG_P%INDICES%NDLUX,EGG_P%INDICES%NDGUN:EGG_P%INDICES%NDGUX)%LON &
 & - (I_COORD%LON / RTD2))
WHERE (TMP > TPI) TMP=TMP - 2.0_JPRB*TPI
TMP = SQRT((TMP ** 2_JPIM) + &
 & ((DAOUEG%PGE(EGG_P%INDICES%NDLUN:EGG_P%INDICES%NDLUX,EGG_P%INDICES%NDGUN:EGG_P%INDICES%NDGUX)%LAT &
 & - (I_COORD%LAT / RTD2)) ** 2_JPIM))
LOCMIN = MINLOC(TMP)
N_POINTS%X  = LOCMIN(1_JPIM)
N_POINTS%Y  = LOCMIN(2_JPIM)  
N_COORD%LON = DAOUEG%PGE(N_POINTS%X,N_POINTS%Y)%LON * RTD2 
N_COORD%LAT = DAOUEG%PGE(N_POINTS%X,N_POINTS%Y)%LAT * RTD2
DEALLOCATE(TMP)
END SUBROUTINE NEAREST_POINTS

FUNCTION FILL_EGGVAR(NROTEQ,REF,CENTER,SW,NE,ERPK,PDL,KGIVO,KSOTRP,NDLUN,NDLUX, &
 & NDGUN,NDGUX,NDLON,NDGL,NBZONL,NBZONG,EBETA,ROT,ZCODIL) RESULT (VAREG)
!Inputs are in 0+Radians , Outputs are in 0+Radians
TYPE(EGGXVAR)                                            :: VAREG
INTEGER(KIND=JPIM),OPTIONAL                              :: NROTEQ,KGIVO,KSOTRP,NDLUN,NDLUX,NDGUN,NDGUX, &
 & NDLON,NDGL,NBZONL,NBZONG
REAL(KIND=JPRB),OPTIONAL                                 :: ERPK,EBETA,ZCODIL
TYPE(DELTA),OPTIONAL                                     :: PDL
TYPE(LOLA),OPTIONAL                                      :: REF,CENTER,SW,NE,ROT


IF (PRESENT(NROTEQ)) THEN
  VAREG%PARAP%NROTEQ     = NROTEQ
ELSE
  VAREG%PARAP%NROTEQ     = 9999999_JPIM
ENDIF
IF (PRESENT(REF)) THEN
  VAREG%PARAG%REF        = REF
ELSE
  VAREG%PARAG%REF%LON    = -999._JPRB
  VAREG%PARAG%REF%LAT    = -999._JPRB
ENDIF
IF (PRESENT(CENTER)) THEN
  VAREG%PARAG%CEN        = CENTER
ELSE
  VAREG%PARAG%CEN%LON    = -999._JPRB
  VAREG%PARAG%CEN%LAT    = -999._JPRB
ENDIF
IF (PRESENT(SW)) THEN
  VAREG%PARAG%SW         = SW
ELSE
  VAREG%PARAG%SW%LON     = -999._JPRB
  VAREG%PARAG%SW%LAT     = -999._JPRB
ENDIF
IF (PRESENT(NE)) THEN
  VAREG%PARAG%NE         = NE
ELSE
  VAREG%PARAG%NE%LON     = -999._JPRB
  VAREG%PARAG%NE%LAT     = -999._JPRB
ENDIF
IF (PRESENT(ERPK)) THEN
  VAREG%PARAP%ERPK       = ERPK
ELSE
  VAREG%PARAP%ERPK       = -999._JPRB
ENDIF
IF (PRESENT(PDL)) THEN
  VAREG%PARAG%EDEL       = PDL
ELSE
  VAREG%PARAG%EDEL%ONX   = -999._JPRB
  VAREG%PARAG%EDEL%ONY   = -999._JPRB
ENDIF
IF (PRESENT(KGIVO)) THEN
  VAREG%PARAP%NGIVO      = KGIVO
ELSE
  VAREG%PARAP%NGIVO      = 9999999_JPIM
ENDIF
IF (PRESENT(KSOTRP)) THEN
  VAREG%PARAP%NSOTRP     = KSOTRP
ELSE
  VAREG%PARAP%NSOTRP     = 9999999_JPIM
ENDIF
IF (PRESENT(NDLUN)) THEN
  VAREG%INDICES%NDLUN    = NDLUN
ELSE
  VAREG%INDICES%NDLUN    = 9999999_JPIM
ENDIF
IF (PRESENT(NDGUN)) THEN
  VAREG%INDICES%NDGUN    = NDGUN
ELSE
  VAREG%INDICES%NDGUN    = 9999999_JPIM
ENDIF
IF (PRESENT(NDLUX)) THEN
  VAREG%INDICES%NDLUX    = NDLUX
ELSE
  VAREG%INDICES%NDLUX    = 9999999_JPIM
ENDIF
IF (PRESENT(NDGUX)) THEN
  VAREG%INDICES%NDGUX    = NDGUX
ELSE
  VAREG%INDICES%NDGUX    = 9999999_JPIM
ENDIF
IF (PRESENT(NDLON)) THEN
  VAREG%INDICES%NDLON    = NDLON
ELSE
  VAREG%INDICES%NDLON    = NDLUX
ENDIF
IF (PRESENT(NDGL)) THEN
  VAREG%INDICES%NDGL     = NDGL
ELSE
  VAREG%INDICES%NDGL     = NDGUX
ENDIF
IF (PRESENT(NBZONL)) THEN
  VAREG%INDICES%NBZONL   = NBZONL
ELSE
  VAREG%INDICES%NBZONL   = 8_JPIM
ENDIF
IF (PRESENT(NBZONG)) THEN
  VAREG%INDICES%NBZONG   = NBZONG
ELSE
  VAREG%INDICES%NBZONG   = 8_JPIM
ENDIF
IF (PRESENT(ZCODIL)) THEN
  VAREG%PARAP%ZCODIL     = ZCODIL
ELSE
  VAREG%PARAP%ZCODIL     = 0.0_JPRB
ENDIF
IF (PRESENT(EBETA)) THEN
  VAREG%PARAP%EBETA      = EBETA
ELSE
  VAREG%PARAP%EBETA      = 0.0_JPRB
ENDIF
IF (PRESENT(ROT)) THEN
  VAREG%PARAG%ROT        = ROT
ELSE
  VAREG%PARAG%ROT%LON    = 0.0_JPRB
  VAREG%PARAG%ROT%LAT    = 0.0_JPRB
ENDIF
END FUNCTION FILL_EGGVAR

FUNCTION OUTEGGX_D(DACAFA) RESULT (DAOUEG_D)
! Inputs coordinates in DACAFA are in 0+Radians
! Outputs coordinates in DAOUEG_D are in 0+Radians(execpt for Min/max Longitudes in -+R)
TYPE(FACAD)                                              :: DACAFA
TYPE(VALOUTEGGX)                                         :: DAOUEG_D

DAOUEG_D=OUTEGGX(DACAFA%VAREGG)
END FUNCTION OUTEGGX_D

FUNCTION OUTEGGX_V(VAREGG) RESULT (DAOUEG_V)
! Inputs coordinates in VAREGG are in 0+Radians
! Outputs coordinates in DAOUEG_V are in 0+Radians(execpt for Min/max Longitudes in -+R)
TYPE(EGGXVAR)                                            :: VAREGG
TYPE(VALOUTEGGX)                                         :: DAOUEG_V

DAOUEG_V=OUTEGGX(VAREGG%PARAP%NROTEQ, &
 & VAREGG%PARAG%REF          , &
 & VAREGG%PARAG%CEN          , &
 & VAREGG%PARAG%SW           , &
 & VAREGG%PARAG%NE           , &
 & VAREGG%PARAP%ERPK         , &
 & VAREGG%PARAG%EDEL         , &
 & VAREGG%PARAP%NGIVO        , &
 & VAREGG%PARAP%NSOTRP       , &
 & VAREGG%INDICES%NDLUN      , &
 & VAREGG%INDICES%NDLUX      , &
 & VAREGG%INDICES%NDGUN      , &
 & VAREGG%INDICES%NDGUX      , &
 & VAREGG%INDICES%NDLON      , &
 & VAREGG%INDICES%NDGL       , &
 & VAREGG%INDICES%NBZONL     , &
 & VAREGG%INDICES%NBZONG     , &
 & VAREGG%PARAP%EBETA        , &
 & VAREGG%PARAG%ROT          , &
 & VAREGG%PARAP%ZCODIL)
END FUNCTION OUTEGGX_V

FUNCTION OUTEGGX_PG(NROTEQ,REF,CENTER,SW,NE,ERPK,PDL,KGIVO,KSOTRP,NDLUN,NDLUX, &
 & NDGUN,NDGUX,NDLON,NDGL,NBZONL,NBZONG,EBETA,ROT,ZCODIL) RESULT (DAOUEG_PG)
! Inputs coordinates are in 0+Radians
! Outputs coordinates in DAOUEG_PG are in 0+Radians(execpt for Min/max Longitudes in -+R)
TYPE(VALOUTEGGX)                                         :: DAOUEG_PG
INTEGER(KIND=JPIM)                                       :: NROTEQ,KGIVO,KSOTRP,NDLUN,NDLUX,NDGUN,NDGUX, &
 & NDLON,NDGL,NBZONL,NBZONG
REAL(KIND=JPRB)                                          :: ERPK,EBETA,ZCODIL
TYPE(DELTA)                                              :: PDL
TYPE(LOLA)                                               :: REF,CENTER,SW,NE,ROT

REAL(KIND=JPRB)                                :: TPI
INTEGER(KIND=JPIM), DIMENSION(1_JPIM:2_JPIM)   :: RLOC
INTEGER(KIND=JPIM)                             :: KULOUT = 6_JPIM, IX, IY, &
 & NDLSA,NDLSUR,NDGSA,NDGEN

TPI    = FPI()
NDLSA  = NDLUN
NDLSUR = NDLUX
NDGSA  = NDGUN
NDGEN  = NDGUX
ALLOCATE(DAOUEG_PG%PGE(NDLSA:NDLSUR,NDGSA:NDGEN))
ALLOCATE(DAOUEG_PG%PGM(NDLSA:NDLSUR,NDGSA:NDGEN))
ALLOCATE(DAOUEG_PG%PGN(NDLSA:NDLSUR,NDGSA:NDGEN))
DAOUEG_PG%VAREGG%PARAP%EBETA    = EBETA    
DAOUEG_PG%VAREGG%PARAP%NROTEQ   = NROTEQ   
DAOUEG_PG%VAREGG%PARAP%ERPK     = ERPK 
DAOUEG_PG%VAREGG%PARAP%ZCODIL   = ZCODIL
DAOUEG_PG%VAREGG%PARAP%NSOTRP   = KSOTRP   
DAOUEG_PG%VAREGG%PARAP%NGIVO    = KGIVO    
DAOUEG_PG%VAREGG%PARAG%EDEL     = PDL    
DAOUEG_PG%VAREGG%PARAG%REF      = REF                                        
DAOUEG_PG%VAREGG%PARAG%CEN      = CENTER          
DAOUEG_PG%VAREGG%PARAG%ROT      = ROT        
DAOUEG_PG%VAREGG%PARAG%SW       = SW         
DAOUEG_PG%VAREGG%PARAG%NE       = NE 
DAOUEG_PG%VAREGG%INDICES%NDLON  = NDLON   
DAOUEG_PG%VAREGG%INDICES%NDGL   = NDGL 
DAOUEG_PG%VAREGG%INDICES%NDLUN  = NDLUN 
DAOUEG_PG%VAREGG%INDICES%NDLUX  = NDLUX 
DAOUEG_PG%VAREGG%INDICES%NDGUN  = NDGUN 
DAOUEG_PG%VAREGG%INDICES%NDGUX  = NDGUX 
DAOUEG_PG%VAREGG%INDICES%NBZONL = NBZONL
DAOUEG_PG%VAREGG%INDICES%NBZONG = NBZONG
IF (DAOUEG_PG%VAREGG%PARAP%ZCODIL >= 0.0) THEN
  ! Non Academic case lmap=.TRUE. see SUEGEO1)
  IF (DAOUEG_PG%VAREGG%PARAP%ERPK <  0.0_JPRB) THEN 
    ! lat-lon case
    ! Input Coords in 0+Radians, Output in 0+Radians
    IF ( DAOUEG_PG%VAREGG%PARAP%NROTEQ >= 0_JPIM ) THEN
      DAOUEG_PG%VAREGG%PARAG%CEN%LON=(DAOUEG_PG%VAREGG%PARAG%SW%LON+DAOUEG_PG%VAREGG%PARAG%NE%LON)/2.0_JPRB
      ! If old cadre and lat-lon case make
      ! modif june 03 if SW%LON > NE%LON then do CENTER%LON=CENTER%LON+TPI
      IF (DAOUEG_PG%VAREGG%PARAG%SW%LON > DAOUEG_PG%VAREGG%PARAG%NE%LON) &
       & DAOUEG_PG%VAREGG%PARAG%CEN%LON=DAOUEG_PG%VAREGG%PARAG%CEN%LON+TPI
      ! centre in middle of SW & NE
      DAOUEG_PG%VAREGG%PARAG%CEN%LAT=(DAOUEG_PG%VAREGG%PARAG%SW%LAT+DAOUEG_PG%VAREGG%PARAG%NE%LAT)/2.0_JPRB 
      DAOUEG_PG%VAREGG%PARAG%CEN=ANGLE_DOMAIN(DAOUEG_PG%VAREGG%PARAG%CEN,TPI,'0+','R')
    END IF
    DO IY=NDGSA,NDGEN
      DO IX=NDLSA,NDLSUR
        DAOUEG_PG%PGE(IX,IY)%LON=ANGLE_DOMAIN(DAOUEG_PG%VAREGG%PARAG%CEN%LON+(REAL(IX,KIND=JPRB)- &
         & (REAL(NDLUX+NDLUN,KIND=JPRB)/2.0_JPRB))*PDL%ONX,TPI,'0+','R')
        DAOUEG_PG%PGE(IX,IY)%LAT=DAOUEG_PG%VAREGG%PARAG%CEN%LAT+(REAL(IY,KIND=JPRB)- &
         & (REAL(NDGUX+NDGUN,KIND=JPRB)/2.0_JPRB))*PDL%ONY
      END DO
    END DO
    DAOUEG_PG%PGM(:,:)     = 1.0_JPRB
    DAOUEG_PG%PGN(:,:)%LON = 0.0_JPRB
    DAOUEG_PG%PGN(:,:)%LAT = 1.0_JPRB
  ELSE
    ! Input Coords in 0+Radians, Output in 0+Radians in EGGX_N  
    CALL EGGX_N(TPI                                   , &
     & RA                                            , &
     & DAOUEG_PG%VAREGG%PARAP%NROTEQ                 , &
     & DAOUEG_PG%VAREGG%PARAG%ROT%LON                , &
     & DAOUEG_PG%VAREGG%PARAG%ROT%LAT                , &
     & DAOUEG_PG%VAREGG%PARAP%EBETA                  , &
     & DAOUEG_PG%VAREGG%PARAG%SW%LON                 , &
     & DAOUEG_PG%VAREGG%PARAG%SW%LAT                 , &
     & DAOUEG_PG%VAREGG%PARAG%NE%LON                 , &
     & DAOUEG_PG%VAREGG%PARAG%NE%LAT                 , &
     & DAOUEG_PG%VAREGG%PARAG%REF%LON                , &
     & DAOUEG_PG%VAREGG%PARAG%REF%LAT                , &
     & DAOUEG_PG%VAREGG%PARAP%ERPK                   , &
     & KULOUT                                        , &
     & DAOUEG_PG%VAREGG%PARAP%NSOTRP                 , &
     & DAOUEG_PG%VAREGG%PARAP%NGIVO                  , &
     & DAOUEG_PG%PGE(:,:)%LON                        , &
     & DAOUEG_PG%PGE(:,:)%LAT                        , &
     & DAOUEG_PG%PGM(:,:)                            , &
     & DAOUEG_PG%PGN(:,:)%LON                        , & 
     & DAOUEG_PG%PGN(:,:)%LAT                        , &
     & NDLSA                                         , &
     & NDLSUR                                        , &
     & NDGSA                                         , &
     & NDGEN                                         , &
     & DAOUEG_PG%VAREGG%INDICES%NDLUN                , &
     & DAOUEG_PG%VAREGG%INDICES%NDLUX                , &
     & DAOUEG_PG%VAREGG%INDICES%NDGUN                , &
     & DAOUEG_PG%VAREGG%INDICES%NDGUX                , &
     & DAOUEG_PG%VAREGG%PARAG%EDEL%ONX               , &
     & DAOUEG_PG%VAREGG%PARAG%EDEL%ONY               , &
     & DAOUEG_PG%VAREGG%PARAG%CEN%LON                , &
     & DAOUEG_PG%VAREGG%PARAG%CEN%LAT)
  ENDIF
  DAOUEG_PG%PGE(NDLUN:NDLUX,NDGUN:NDGUX) = RESHAPE(ANGLE_DOMAIN(&
   & RESHAPE(DAOUEG_PG%PGE(NDLUN:NDLUX,NDGUN:NDGUX),(/(NDLUX-NDLUN+1_JPIM)*(NDGUX-NDGUN+1_JPIM)/)),TPI,'-+','R'), &
   & (/(NDLUX-NDLUN+1_JPIM),(NDGUX-NDGUN+1_JPIM)/))
ELSE
  ! Academic case LMAP=.FALSE. see SUEGEO1
  DO IY=NDGSA,NDGEN
    DO IX=NDLSA,NDLSUR
      DAOUEG_PG%PGE(IX,IY)%LON=REAL(IX)
      DAOUEG_PG%PGE(IX,IY)%LAT=REAL(IY)
    END DO
  END DO
  DAOUEG_PG%PGM(:,:)     = 1.0_JPRB
  DAOUEG_PG%PGN(:,:)%LON = 0.0_JPRB
  DAOUEG_PG%PGN(:,:)%LAT = 1.0_JPRB
ENDIF
DAOUEG_PG%RMAX%LON = MAXVAL(DAOUEG_PG%PGE(NDLUN:NDLUX,NDGUN:NDGUX)%LON)
DAOUEG_PG%RMAX%LAT = MAXVAL(DAOUEG_PG%PGE(NDLUN:NDLUX,NDGUN:NDGUX)%LAT)
DAOUEG_PG%RMIN%LON = MINVAL(DAOUEG_PG%PGE(NDLUN:NDLUX,NDGUN:NDGUX)%LON)
DAOUEG_PG%RMIN%LAT = MINVAL(DAOUEG_PG%PGE(NDLUN:NDLUX,NDGUN:NDGUX)%LAT)
RLOC               = MAXLOC(DAOUEG_PG%PGE(NDLUN:NDLUX,NDGUN:NDGUX)%LAT)
DAOUEG_PG%RMXLAT%X = RLOC(1_JPIM)
DAOUEG_PG%RMXLAT%Y = RLOC(2_JPIM)
RLOC               = MAXLOC(DAOUEG_PG%PGE(NDLUN:NDLUX,NDGUN:NDGUX)%LON)
DAOUEG_PG%RMXLON%X = RLOC(1_JPIM)
DAOUEG_PG%RMXLON%Y = RLOC(2_JPIM)
RLOC               = MINLOC(DAOUEG_PG%PGE(NDLUN:NDLUX,NDGUN:NDGUX)%LAT)
DAOUEG_PG%RMNLAT%X = RLOC(1_JPIM)
DAOUEG_PG%RMNLAT%Y = RLOC(2_JPIM)
RLOC               = MINLOC(DAOUEG_PG%PGE(NDLUN:NDLUX,NDGUN:NDGUX)%LON)
DAOUEG_PG%RMNLON%X = RLOC(1_JPIM)
DAOUEG_PG%RMNLON%Y = RLOC(2_JPIM)
! RMAX   CONTIENT LA LONGITUDE (in -+R) ET LA LATITUDE MAXIMALES
! RMIN   CONTIENT LA LONGITUDE (in -+R) ET LA LATITUDE MINIMALES
! RMXLAT CONTIENT LES INDICES DE LA LATITUDE MAXIMALE
! RMXLON CONTIENT LES INDICES DE LA LONGITUDE MAXIMALE
! RMNLAT CONTIENT LES INDICES DE LA LATITUDE MINIMALE
! RMNLON CONTIENT LES INDICES DE LA LONGITUDE MINIMALE
END FUNCTION OUTEGGX_PG

FUNCTION NBPTS_DOM_X(NBP_CI,DE) RESULT (NBP_CIE)
TYPE (NBPTS)                                             ::  NBP_CIE
TYPE (NBPTS), INTENT(IN)                                 ::  NBP_CI 
INTEGER(KIND=JPIM), INTENT(IN),OPTIONAL                  ::  DE

INTEGER(KIND=JPIM)                             ::  I, J, K, IA, TDE

IF (PRESENT(DE)) THEN
  TDE = DE
ELSE
  TDE = 11_JPIM
END IF
NBP_CIE%ONX = 9999999_JPIM
NBP_CIE%ONY = 9999999_JPIM
DO I=1_JPIM,20     ! must be even
  DO J=0_JPIM,20
    DO K=0_JPIM,20
      IA = (2_JPIM**I)*(3_JPIM**J)*(5_JPIM**K)
      IF (IA >= (NBP_CI%ONX+TDE) ) NBP_CIE%ONX = MIN(IA,NBP_CIE%ONX)
      IF (IA >= (NBP_CI%ONY+TDE) ) NBP_CIE%ONY = MIN(IA,NBP_CIE%ONY)
    END DO
  END DO
END DO
END FUNCTION NBPTS_DOM_X

FUNCTION NBPTS_DOM_PRINT(NBP_CI,DE) RESULT (NBP_CIE)
TYPE (NBPTS)                                             ::  NBP_CIE, NBP, NBPI
TYPE (NBPTS), INTENT(IN)                                 ::  NBP_CI 
INTEGER(KIND=JPIM), INTENT(IN),OPTIONAL                  ::  DE

INTEGER(KIND=JPIM)                             ::  I, TDE

IF (PRESENT(DE)) THEN
  TDE = DE
ELSE
  TDE = 11_JPIM
END IF
WRITE(*,"(' =======================================================')")
WRITE(*,"(' | Avec nombre de points en X =',I5,' et en Y =',I5)") NBP_CI%ONX,NBP_CI%ONY
WRITE(*,"(' | et espace de : ',I5,' Alors les VALEURS ENCADRANT sont : ')") TDE
WRITE(*,"(' =======================================================')") 
WRITE(*,"(' |  I  |NBP X|NDLON|diff ||NBP Y| NDGL|diff |')")
WRITE(*,"(' -------------------------------------------')")
DO I=-20_JPIM,20_JPIM
  NBPI%ONX=MAX(NBP_CI%ONX+I,0_JPIM)
  NBPI%ONY=MAX(NBP_CI%ONY+I,0_JPIM)
  NBP=NBPTS_DOM_X(NBPI,DE)
  IF (I == 0_JPIM) THEN
    NBP_CIE=NBP
    WRITE(*,"(' -----------------------------------------')")
  END IF
  WRITE(*,"(' ',7('|',I5),'|')") I,NBPI%ONX,NBP%ONX,NBP%ONX-NBPI%ONX,NBPI%ONY,NBP%ONY,NBP%ONY-NBPI%ONY
  IF (I == 0_JPIM) WRITE(*,"(' ------------------------------------------')")
END DO
WRITE(*,"(' =======================================================')") 
END FUNCTION NBPTS_DOM_PRINT

FUNCTION NBPTS_SPECT(TAB,PIV,LWR,DE) RESULT (RET)
! Calcule la valeur optimale de NDLON ou NDGL connaissant NDLUX ou NDGUX
! Les valeurs ayant servies de test sont : 1, 2, 20, 205, 216, 228, 230, 244, 245, 246 312, 1000
INTEGER(KIND=JPIM),PARAMETER                           :: IM=13, JM=7, KM=5, LIM=10000_JPIM ! valeurs limites 

INTEGER(KIND=JPIM), INTENT(IN), OPTIONAL                            :: PIV,DE ! NDLUX ou NDGUX, extension E
LOGICAL, INTENT(IN), OPTIONAL                                       :: LWR ! affichage 
INTEGER(KIND=JPIM), INTENT(OUT), DIMENSION(:,:)                     :: TAB ! tableau des puissances triC)es
INTEGER(KIND=JPIM)                                                  :: RET ! valeur de NDLON ou NDGL

INTEGER(KIND=JPIM)                                     :: I, J, K, U, V, TPIV, IX, TDE, IXX
LOGICAL                                                :: TLWR

IF (PRESENT(LWR)) THEN
  TLWR = LWR
ELSE
  TLWR = .FALSE.
END IF
IF (PRESENT(PIV)) THEN
  TPIV = PIV
ELSE
  TPIV = -1_JPIM
END IF
IF (PRESENT(DE)) THEN
  TDE = DE
ELSE
  TDE = 11_JPIM
END IF
U   = 0_JPIM ! taille de TAB au fur et a mesure de sa creation
IXX = 0_JPIM ! Index si valeur parfaite TPIV+TDE
IX  = 1_JPIM ! au debut la bonne valeur est la premiere
TAB = 0_JPIM 
! Generation des puissances de 2,3,5
DO I=1_JPIM,IM     ! must be even
  DO J=0_JPIM,JM
    DO K=0_JPIM,KM
      RET = (2_JPIM**I)*(3_JPIM**J)*(5_JPIM**K) ! Valeur possible
      IF ((RET-TDE > 0_JPIM).AND.(RET <= LIM)) THEN ! restons dans les limites
        ! tri du tableau
        TRI:  DO V=U,1_JPIM,-1_JPIM ! trions RET dans TAB en partant du haut (valeurs les plus fortes)
          IF (TAB(V,1) < RET) EXIT TRI ! place trouvee
          TAB(V+1,:) = TAB(V,:) ! Les elements superieurs sont decales vers le haut au fur et a mesure
        END DO TRI
        !!!! print *, "================================="
        !!!! print *, "==> ret  = ", RET," v+1 = ",V+1
        TAB(V+1,1) = RET ! inserons la valeur a son endroit trie de TAB
        TAB(V+1,2) = I
        TAB(V+1,3) = J
        TAB(V+1,4) = K
        U = U + 1_JPIM ! index libre suivant , taille du tableau TAB : U
        ! Reperage de l'index verifant la contrainte exactement ou immediatement superieur a la valeur testee 
        !!!! print *,"==> TPIV = ", TPIV, "TDE = ", TDE
        IF (TPIV+TDE == RET) THEN ! valeur exacte trouvee 
          IXX = V+1 ! On pourrait faire un exit des 'DO' mais on n'afficherait pas tout le tableau
        !!!! print *,"--------1)  IXX = ",IXX," IX = ",IX
        ELSE
          IF (TPIV+TDE > RET) THEN  ! si valeur intercalee sous TPIV+TDE alors ajouter 1 aux index
            IX = IX + 1 ! valeur la plus proche inferieure
            IF (IXX > 0) IXX = IXX + 1 ! si on a deja eu une egalitC), elle doit suivre les insertions
          ENDIF
        END IF
        !!!! print *,"--------2)  IXX = ",IXX," IX = ",IX
      END IF
    END DO
  END DO
END DO
! Maj du cas particulier
IF (IXX > 0) IX = IXX ! c'est mieux si la valeur exacte existe
! Affichage si demande
IF (TLWR) THEN
  WRITE (*,"('----------------------------------------------------------------')")
  IF (TPIV >= 0_JPIM) THEN ! mode avec valeur choisie
    WRITE (*,"('|        SPECTRAL LIMITS  ( closer best value is => )          |')")
    IF (TPIV >= 0_JPIM) WRITE (*,"('| Your value is: ',I4,', best limit is: ',I5,', delta is : ',I3,'/',I2,' |')") &
                              & TPIV, TAB(IX,1), TAB(IX,1)-TPIV, TDE
  ELSE ! mode tableau complet
    WRITE (*,"('|        SPECTRAL LIMITS                                       |')")
  END IF
  WRITE (*,"('----------------------------------------------------------------')")
  WRITE (*,"('|   IX ||  Value   |  Limit   |   2**n   |   3**m   |  5**p    |')")
  WRITE (*,"('----------------------------------------------------------------')")
  IF (TPIV < 0_JPIM) THEN ! mode tableau complet
    DO I=1,U-1
      WRITE (*,"('|  ',I3,' ||',5(I10,'|'))") I,TAB(I,1)-TDE,(TAB(I,J),J=1,4)
    END DO
  ELSE ! mode avec valeur choisie
    ! au plus les 10 lignes precedentes
    IF (IX > 1_JPIM) THEN ! si IX est le premier il est inscrit ligne suivante
      DO I=MAX(IX-10,1),MAX(IX-1,1)
        WRITE (*,"('|  ',I3,' ||',5(I10,'|'))") I,TAB(I,1)-TDE,(TAB(I,J),J=1,4)
      END DO
    END IF
    ! Ligne reperee
    WRITE (*,"('|=>',I3,' ||',5(I10,'|'))") IX,TAB(IX,1)-TDE,(TAB(IX,J),J=1,4)
    ! au plus les 10 lignes suivantes
    IF (IX < U) THEN ! si IX est le dernier il est inscrit ligne precedente
      DO I=MIN(U,IX+1),MIN(U,IX+10)
        WRITE (*,"('|  ',I3,' ||',5(I10,'|'))") I,TAB(I,1)-TDE,(TAB(I,J),J=1,4)
      END DO
    END IF
    WRITE (*,"('----------------------------------------------------------------')")
  END IF
END IF
! Renvoi de la valeur d'index reperable du tableau TAB (intent=OUT)
RET = IX
END FUNCTION NBPTS_SPECT

FUNCTION MAX_INDEXES(NBP,LWR) RESULT (NBP_CIE)
! compute NDLON, NDGL with 11 points extension zone E
! NDLUX,NDGUX given
TYPE(NBPTS), INTENT(IN)                           :: NBP ! NDLUX,NDGUX 
LOGICAL, INTENT(IN), OPTIONAL                     :: LWR ! verbose or not
TYPE(NBPTS)                                       :: NBP_CIE ! NDLON, NDGL
INTEGER(KIND=JPIM)                             :: RET 
INTEGER(KIND=JPIM), DIMENSION(1:200,1:4)       :: TAB 
LOGICAL                                        :: TLWR

IF (PRESENT(LWR)) THEN
  TLWR = LWR
ELSE
  TLWR = .FALSE.
END IF

RET = NBPTS_SPECT(TAB,NBP%ONX,TLWR)
NBP_CIE%ONX = TAB(RET,1)
RET = NBPTS_SPECT(TAB,NBP%ONY,TLWR)
NBP_CIE%ONY = TAB(RET,1)
END FUNCTION MAX_INDEXES

FUNCTION TRUNCA(NBP_CIE,CTT) RESULT (TRC)
! Truncations depending NDLON, NDGL
TYPE(NBPTS),INTENT(IN)                           :: NBP_CIE ! NDLON, NDGL
CHARACTER(LEN=1),INTENT(IN)                      :: CTT ! quadratic or linear
TYPE(TRUNC)                                      :: TRC ! Truncations
INTEGER(KIND=JPIM)                             :: TRONC

SELECT CASE (CTT)
CASE ('L','l')
  TRONC = 2_JPIM !linear
CASE ('Q','q')             
  TRONC = 3_JPIM !quadradic
END SELECT
TRC%NMSMAX = INT((NBP_CIE%ONX - 1_JPIM)/TRONC)
TRC%NSMAX  = INT((NBP_CIE%ONY - 1_JPIM)/TRONC)
END FUNCTION TRUNCA

END MODULE EGGX_TOOLS

