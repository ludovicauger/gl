MODULE DOMOLALO_MOD
!
!Version 2008.0911 JD Gril
!
#include "mykind.h"
!
  USE PARKIND1, ONLY : JPIM, JPRB
  USE CONSTANTES_STANDART, ONLY : C1YES, C1RNO, LENCH, CDEGR, DTR, CRADN, LENNF, FPI
  USE NEW_TYPES, ONLY : VALOUTEGGX, DELT=>DELTA, EGGXVAR
  USE DEBUG_MOD, ONLY : OPEN_DEBUG, CLOSE_DEBUG, FREE_FILEID
  USE EGGPACK, ONLY : PARAM_PROJ, PGN, NBPTS, XY, ERROR, DOMI, INFO_PP_PRINT, REF_DATAS, LATLON_TO_XY, XY_TO_LATLON
  USE EGGX_TOOLS, ONLY :  FILL_EGGVAR, OUTEGGX, NBPTS_DOM_X, NBPTS_DOM_PRINT
  USE EGGANGLES, ONLY : LOLA, VAL_LAT, LOLAD, LOLAR, ANGLE_DOMAIN, SIZE_W2E
  USE NAMLIST, ONLY : OUT_NAM

  IMPLICIT NONE

  
CONTAINS 

  INTEGER(KIND=JPIM) FUNCTION YRMA (NARG) RESULT (IRROR)

    INTEGER(KIND=JPIM), INTENT(IN)                                          :: NARG


    TYPE (LOLA)                                                 :: REF, CEN, SW, NE
    TYPE(EGGXVAR)                                               :: VAREGGI
    TYPE(VALOUTEGGX)                                            :: DAOUEG        
    TYPE (LOLA), DIMENSION(1_JPIM:8_JPIM)                       :: PP
    TYPE (LOLA), DIMENSION(:,:), ALLOCATABLE                    :: GLOLA
    TYPE (XY)                                                   :: MINI, MAXI, XY_CEN
    TYPE (XY), DIMENSION(1_JPIM:8_JPIM)                         :: XY_PP
    TYPE (PARAM_PROJ)                                           :: PARAPRJ
    TYPE (NBPTS)                                                :: NBP, NBPX, PLUS
    TYPE (DELT)                                                 :: RES
    TYPE (PGN), DIMENSION(:,:), ALLOCATABLE                     :: GPGN
    TYPE (DOMI)                                                 :: GINFO
    TYPE (ERROR)                                                :: ERR
    INTEGER(KIND=JPIM)                                          :: IN, OU, OUD, I, IOS, NARG_OFF, XNBP, IRR
    INTEGER(KIND=JPIM), PARAMETER                               :: MAX_XNBP = 60, DE = 11
    REAL(KIND=JPRB)                                             :: SOUTH, NORTH, WEST, EAST, RESOL, TPI, X
    REAL(KIND=JPRB), DIMENSION(:,:), ALLOCATABLE                :: GMF
    CHARACTER(LEN=LENNF)                                        :: CI
    CHARACTER(LEN=LENCH*LENCH)                                  :: OPTION                                     
    CHARACTER (LEN=6_JPIM), DIMENSION(1_JPIM:8_JPIM), PARAMETER :: PT = (/'SW    ','SE    ','NE    ','NW    ', &
         'RFLONN','RFLONS','RFLATW','RFLATE'/)
    LOGICAL                                                     :: LDG, LAUTO
    !
    ! A cause du compilateur hp jusqu a la version 2.5.3
    ! ou il faut utiliser le getarg de la lib77 (avec +U77)
    !
    _EXTERN1_(IARGC, GETARG)

    NAMELIST /NAML/ SOUTH, NORTH, WEST, EAST, RESOL, LAUTO

    IRROR= 0_JPIM
    LAUTO =.FALSE. ! question par defaut si cas particulier, sinon choix auto
    !LDG  = _W_FLG_
    LDG  = .TRUE.
    OUD  = OPEN_DEBUG(LDG)
    IN   = FREE_FILEID(10_JPIM)
    OU   = FREE_FILEID(IN+1_JPIM)
    TPI  = FPI()

    NARG_OFF=0_JPIM  
    XNBP=8_JPIM
    IF (NARG > 1_JPIM) THEN
       CALL GETARG (1_JPIM, OPTION)
       IF (TRIM(OPTION)=="-X") THEN
          CALL GETARG (2_JPIM, OPTION) ; READ (OPTION, *) XNBP
          IF ((XNBP >= 0_JPIM).AND.(XNBP <= 60_JPIM)) THEN
             NARG_OFF=2_JPIM
          ELSE
             WRITE (*,*) 'EXTRA POINTS BETWEEN 0 AND ',MAX_XNBP
             WRITE (*,*) 'YOUR VALUE : ',XNBP,' => ABORT !!!'
             IRROR=-2_JPIM
             RETURN          
          END IF
       END IF
    END IF
    WRITE (*,*) 'EXTRA POINTS ARE SET TO :',XNBP 
    SELECT CASE (NARG-NARG_OFF)
    CASE (1_JPIM)
       CALL GETARG(1_JPIM+NARG_OFF,CI)
       OPEN(IN,FILE=CI,STATUS='UNKNOWN')
       WRITE (*,*) 'NAMELIST file ',TRIM(CI),' opened'
       READ(IN,NAML)
       CLOSE(IN)
    CASE (5_JPIM)
       CI ='CMD_LINE'
       CALL GETARG (1_JPIM+NARG_OFF, OPTION) ; READ (OPTION, *) SOUTH
       CALL GETARG (2_JPIM+NARG_OFF, OPTION) ; READ (OPTION, *) NORTH
       CALL GETARG (3_JPIM+NARG_OFF, OPTION) ; READ (OPTION, *) WEST
       CALL GETARG (4_JPIM+NARG_OFF, OPTION) ; READ (OPTION, *) EAST
       CALL GETARG (5_JPIM+NARG_OFF, OPTION) ; READ (OPTION, *) RESOL    
    CASE default
       CI ='INTERACTIVE_MODE'
       WRITE (*,*) '--1-- Enter SOUTH Latitude (in degrees) :'
       READ (*,*) SOUTH
       WRITE (*,*) '--2-- Enter NORTH Latitude (in degrees) :'
       READ (*,*) NORTH
       WRITE (*,*) '--3-- Enter WEST Longitude (in degrees) :'
       READ (*,*) WEST
       WRITE (*,*) '--4-- Enter EAST Longitude (in degrees) :'
       READ (*,*) EAST
       WRITE (*,*) '--5-- Enter RESOLUTION (in meters)      :'
       READ (*,*) RESOL
    END SELECT
    ! Validation
    WEST = ANGLE_DOMAIN(WEST)
    EAST = ANGLE_DOMAIN(EAST)
    WRITE (*,*) '======================================================='
    WRITE (*,*) 'INPUTS from : ',TRIM(CI), ' ARE (in degrees-meters) :'
    WRITE (*,*) '======================================================='
    IF (VAL_LAT(SOUTH) >= 0_JPIM) THEN
       WRITE (*,*) 'OK : SOUTH = ',SOUTH
    ELSE
       WRITE (*,*) 'KO : SOUTH = ',SOUTH
       IRROR=-3_JPIM
       RETURN
    END IF
    IF (VAL_LAT(NORTH) >= 0_JPIM) THEN
       WRITE (*,*) 'OK : NORTH = ',NORTH
    ELSE
       WRITE (*,*) 'KO : NORTH = ',NORTH
       IRROR=-3_JPIM
       RETURN
    END IF
    IF (SOUTH > NORTH) THEN
       WRITE (*,*) 'KO : SOUTH = ',SOUTH,'> NORTH = ',NORTH
       IRROR=-3_JPIM
       RETURN
    END IF
    WRITE (*,*) 'WEST  = ',WEST
    WRITE (*,*) 'EAST  = ',EAST
    WRITE (*,*) 'RESOL = ',RESOL
    RES%ONX = RESOL
    RES%ONY = RESOL
    !
    ! Calcul du point de reference de la projection du domaine a creer
    ! Ce point est en general le centre du domaine Lat-Lon
    ! Pour Mercator , faire NORTH-SOUTH=0. avec North dans [0,83B0]
    ! Pour Stereo P , faire NORTH=90. ou SOUTH=-90 et WEST=EAST
    !  
    REF = DETER_REF(SOUTH,NORTH,WEST,EAST,LAUTO)
1   CONTINUE
    WRITE(OUD,*) '============================================='
    WRITE(OUD,*) 'Coordonnees en Degres du point de reference :'
    WRITE(OUD,*) '============================================='
    WRITE(OUD,"(' REF%LON = ',G17.10,3X,'REF%LAT = ',G17.10)") REF
    !
    ! Calcul des parametres de projection
    !
    PARAPRJ=REF_DATAS(REF)
    if (LDG) CALL INFO_PP_PRINT(PARAPRJ)
    !
    ! Calcul des points carateristiques
    !
    PP(1)%LAT = ANGLE_DOMAIN(SOUTH*DTR,TPI,'-+',CRADN) ; PP(1)%LON = ANGLE_DOMAIN(WEST*DTR,TPI,'-+',CRADN)     ! SW
    PP(2)%LAT = ANGLE_DOMAIN(SOUTH*DTR,TPI,'-+',CRADN) ; PP(2)%LON = ANGLE_DOMAIN(EAST*DTR,TPI,'-+',CRADN)     ! SE
    PP(3)%LAT = ANGLE_DOMAIN(NORTH*DTR,TPI,'-+',CRADN) ; PP(3)%LON = ANGLE_DOMAIN(EAST*DTR,TPI,'-+',CRADN)     ! NE
    PP(4)%LAT = ANGLE_DOMAIN(NORTH*DTR,TPI,'-+',CRADN) ; PP(4)%LON = ANGLE_DOMAIN(WEST*DTR,TPI,'-+',CRADN)     ! NW
    PP(5)%LAT = ANGLE_DOMAIN(NORTH*DTR,TPI,'-+',CRADN) ; PP(5)%LON = ANGLE_DOMAIN(REF%LON*DTR,TPI,'-+',CRADN)  ! RFLONN 
    PP(6)%LAT = ANGLE_DOMAIN(SOUTH*DTR,TPI,'-+',CRADN) ; PP(6)%LON = ANGLE_DOMAIN(REF%LON*DTR,TPI,'-+',CRADN)  ! RFLONS 
    IF (PARAPRJ%TYPE_PJ == "S") THEN
       IF (SIZE_W2E(ANGLE_DOMAIN(WEST*DTR,TPI,'-+',CRADN),ANGLE_DOMAIN(EAST*DTR,TPI,'-+',CRADN),TPI) >= TPI) THEN
          IF(PARAPRJ%POLE == 1_JPIM) THEN
             PP(7)%LAT = PP(6)%LAT ; PP(7)%LON = ANGLE_DOMAIN(PP(6)%LON-(TPI/2.0_JPRB),TPI,'-+',CRADN)   ! RFLATW 
             PP(8)%LAT = PP(6)%LAT ; PP(8)%LON = ANGLE_DOMAIN(PP(6)%LON+(TPI/2.0_JPRB),TPI,'-+',CRADN)   ! RFLATE
          ELSE
             PP(7)%LAT = PP(5)%LAT ; PP(7)%LON = ANGLE_DOMAIN(PP(6)%LON-(TPI/2.0_JPRB),TPI,'-+',CRADN)   ! RFLATW 
             PP(8)%LAT = PP(5)%LAT ; PP(8)%LON = ANGLE_DOMAIN(PP(6)%LON+(TPI/2.0_JPRB),TPI,'-+',CRADN)   ! RFLATE
          END IF
       ELSE
          ! MIDLATW
          PP(7)%LAT = ANGLE_DOMAIN(((SOUTH+NORTH)/2.0_JPRB)*DTR,TPI,'-+',CRADN) ; PP(7)%LON = ANGLE_DOMAIN(WEST*DTR,TPI,'-+',CRADN)
          ! MIDLATE 
          PP(8)%LAT = ANGLE_DOMAIN(((SOUTH+NORTH)/2.0_JPRB)*DTR,TPI,'-+',CRADN) ; PP(8)%LON = ANGLE_DOMAIN(EAST*DTR,TPI,'-+',CRADN)
       ENDIF
    ELSE IF (PARAPRJ%TYPE_PJ == "M") THEN
          ! MIDLATW
          PP(7)%LAT = ANGLE_DOMAIN(((SOUTH+NORTH)/2.0_JPRB)*DTR,TPI,'-+',CRADN) ; PP(7)%LON = ANGLE_DOMAIN(WEST*DTR,TPI,'-+',CRADN)
          ! MIDLATE
          PP(8)%LAT = ANGLE_DOMAIN(((SOUTH+NORTH)/2.0_JPRB)*DTR,TPI,'-+',CRADN) ; PP(8)%LON = ANGLE_DOMAIN(EAST*DTR,TPI,'-+',CRADN)
    ELSE
       PP(7)%LAT = ANGLE_DOMAIN(REF%LAT*DTR,TPI,'-+',CRADN) ; PP(7)%LON = ANGLE_DOMAIN(WEST*DTR,TPI,'-+',CRADN)   ! RFLATW
       PP(8)%LAT = ANGLE_DOMAIN(REF%LAT*DTR,TPI,'-+',CRADN) ; PP(8)%LON = ANGLE_DOMAIN(EAST*DTR,TPI,'-+',CRADN)   ! RFLATE
    END IF
    WRITE(OUD,*) '======================================='
    WRITE(OUD,*) 'Points Caracteristiques en degrees -+ :'
    WRITE(OUD,*) '======================================='
    WRITE(OUD,"('            LON                LAT')")
    WRITE(OUD,"(1X,A,' : ',2G17.10)") (PT(I),LOLAD(PP(I)),I=1,8)
    !
    ! Passage en XY
    !
    XY_PP(1:8) = LATLON_TO_XY(PP(1:8),PARAPRJ,TPI)
    WRITE(OUD,*) '==============================='
    WRITE(OUD,*) 'Points Caracteristiques en XY :'
    WRITE(OUD,*) '==============================='
    WRITE(OUD,"('            X                  Y')")
    WRITE(OUD,"(1X,A,' : ',2G17.10)") (PT(I),XY_PP(I),I=1,8)
    !
    ! Calcul de Xmin, Xmax, Ymin, Ymax
    !
    MINI = XY_MINI(XY_PP)
    MAXI = XY_MAXI(XY_PP)
    IF ((MAXI%Y*MINI%Y < 0.0_JPRB).AND.(PARAPRJ%TYPE_PJ == "L")) THEN
       WRITE(OUD,*) '====================================='
       WRITE(OUD,*) '>>>>>>> Pole dans domaine => Stereo.P'
       WRITE(OUD,*) '====================================='
       REF%LAT=SIGN(90.0_JPRB,PARAPRJ%POLE)
       GOTO 1
    ENDIF
    !
    ! Calcul du centre du domaine a cree
    !
    IF (WEST == EAST) THEN
       XY_CEN%X = XY_PP(5)%X  ! X REF 
    ELSE
       XY_CEN%X = (MAXI%X+MINI%X)/2.0_JPRB
    ENDIF
    XY_CEN%Y = (MAXI%Y+MINI%Y)/2.0_JPRB 
    WRITE(OUD,*) '======================================'
    WRITE(OUD,*) 'Valeurs Mini et Maxi et Centre en XY :'
    WRITE(OUD,*) '======================================'
    WRITE(OUD,"('             X                  Y')")
    WRITE(OUD,"(' MINI   : ',2(1X,G17.10))") MINI
    WRITE(OUD,"(' MAXI   : ',2(1X,G17.10))") MAXI
    WRITE(OUD,"(' XY_CEN : ',2(1X,G17.10))") XY_CEN
    CEN     = XY_TO_LATLON(XY_CEN,PARAPRJ,TPI)
    CEN%LON = CEN%LON/DTR
    CEN%LAT = CEN%LAT/DTR
    CEN     = ANGLE_DOMAIN(CEN,TPI,'-+',CDEGR)
    WRITE(OUD,*) '=========================================='
    WRITE(OUD,*) 'Coordonnees en Degres du point du centre :'
    WRITE(OUD,*) '=========================================='
    WRITE(OUD,"(' CEN%LON = ',G17.10,3X,'CEN%LAT = ',G17.10)") CEN%LON,CEN%LAT
    !
    ! Calcul du nb de pt (ndlux-ndlun+1,ndgux-ndgun+1) en x et y
    !
    IF (WEST == EAST) THEN
       NBP%ONX = INT((((MAXI%X-MINI%X)*2.0_JPRB)/RES%ONX)+1,JPIM)  ! 2*(MAXI%X-REF%X)
    ELSE  
       NBP%ONX = INT(((MAXI%X-MINI%X)/RES%ONX)+1,JPIM)
    ENDIF
    NBP%ONY = INT(((MAXI%Y-MINI%Y)/RES%ONY)+1,JPIM)
    WRITE(OUD,*) '======================================='
    WRITE(OUD,*) 'Nombre de point en X et Y (C+I) avant :'
    WRITE(OUD,*) '======================================='
    WRITE(OUD,"('          X   Y')")
    WRITE(OUD,"(' NBP   : ',2I4)") NBP
    !
    ! Majoration du nb de pts
    !
    PLUS%ONX = XNBP
    PLUS%ONY = XNBP
    IF (((ABS(ANGLE_DOMAIN(WEST)-ANGLE_DOMAIN(EAST)) == 0.0_JPRB).OR. &
         (ABS(ANGLE_DOMAIN(WEST)-ANGLE_DOMAIN(EAST)) == 2.0_JPRB*TPI)).AND.(PARAPRJ%TYPE_PJ == "M")) PLUS%ONX=0_JPIM
    IF (PARAPRJ%TYPE_PJ == "L") THEN
       IF (PARAPRJ%POLE < 0_JPIM) THEN
          X = MINI%Y
       ELSE
          X = MAXI%Y
       END IF
       DO WHILE ((PARAPRJ%POLE*X > -RES%ONY*PLUS%ONY ).AND.(PLUS%ONY > 0_JPIM))
          PLUS%ONY = PLUS%ONY-1_JPIM
       END DO
    END IF
    WRITE(OUD,*) '===================================='
    WRITE(OUD,*) 'Nombre de point en plus en X et Y  :'
    WRITE(OUD,*) '===================================='
    WRITE(OUD,"('          X   Y')")
    WRITE(OUD,"(' PLUS  : ',2I4)") PLUS
    NBP%ONX = NBP%ONX+(PLUS%ONX*2_JPIM)
    NBP%ONY = NBP%ONY+(PLUS%ONY*2_JPIM)
    !
    ! Calcul du nb de pt (ndlon,ndgl) en x et y
    !
    IF (LAUTO) THEN
       NBPX = NBPTS_DOM_X(NBP,DE)
       ! optimisation
       NBP%ONX =  NBPX%ONX - DE
       NBP%ONY =  NBPX%ONY - DE   
       WRITE (*,*) '================================================'
       WRITE (*,*) '>  Number of points in C+I adapted to NDLON,NDGL'
       WRITE (*,*) '> ',DE,' points for Extension zone (auto mode)'
       WRITE (*,*) '================================================'            
    ELSE
       NBPX = NBPTS_DOM_PRINT(NBP,DE)
    ENDIF
    WRITE(OUD,*) '======================================='
    WRITE(OUD,*) 'Nombre de point en X et Y (C+I) apres :'
    WRITE(OUD,*) '======================================='
    WRITE(OUD,"('          X   Y')")
    WRITE(OUD,"(' NBP   : ',2I4)") NBP
    WRITE(OUD,*) '==================================='
    WRITE(OUD,*) 'Nombre de point en X et Y (C+I+E) :'
    WRITE(OUD,*) '==================================='
    WRITE(OUD,"('          X   Y')")
    WRITE(OUD,"(' NBPX  : ',2I4)") NBPX
    !
    ! Calcul du domaine a cree (sortie au format standard)
    ! 
    SW%LON     = -999._JPRB
    SW%LAT     = -999._JPRB
    NE%LON     = -999._JPRB
    NE%LAT     = -999._JPRB
    REF    = ANGLE_DOMAIN(LOLAR(REF),TPI,'-+','R')
    CEN    = ANGLE_DOMAIN(LOLAR(CEN),TPI,'-+','R')
    VAREGGI = FILL_EGGVAR(-1_JPIM,REF,CEN,SW,NE,0._JPRB,RES,0_JPIM,0_JPIM,1_JPIM,NBP%ONX,1_JPIM,NBP%ONY)
    DAOUEG = OUTEGGX(VAREGGI)
    IRR = OUT_NAM(CI, DAOUEG) 

    WRITE (*,*) '==========================='
    WRITE (*,*) 'Fichier Namelist cree      :'
    WRITE (*,*) '==========================='
    IOS = CLOSE_DEBUG()
    IF (IOS > 0_JPIM) WRITE (*,*) 'Erreur fermeture /dev/null'!  

  END FUNCTION YRMA

  FUNCTION DETER_REF(S,N,W,E,LOTO) RESULT (RF)
    !
    ! Definition du centre d'un domaine Lat-Lon.
    ! Le Domaine s'etant de l'W a l'E dans le sens
    ! contraire des aiguilles d une montre en regardant
    ! vers le Sud depuis le Nord.
    !
    TYPE (LOLA)                                              :: RF
    REAL(KIND=JPRB), INTENT(IN)                              :: S, N, W, E
    LOGICAL, INTENT(IN), OPTIONAL                            :: LOTO
  
    REAL(KIND=JPRB)                                :: ST, NT, WT, ET, MODIF
    CHARACTER(LEN=LENCH*LENCH)                     :: REP 
    LOGICAL                                        :: LOTOTMP

    IF (PRESENT(LOTO)) THEN
       LOTOTMP = LOTO
    ELSE
       LOTOTMP = .FALSE.
    ENDIF
    !
    ! Convertir en DG -+
    !
    ST = S
    NT = N
    WT = ANGLE_DOMAIN(W)
    ET = ANGLE_DOMAIN(E)
    !
    ! Latitude
    !
    IF ((NT+ST) == 0.0_JPRB) THEN        ! Mercator
       IF ((NT > 70._JPRB).OR.(ST < -70._JPRB)) THEN
          WRITE (*,*) "For Mercator , N ou |S| in [0,70B0] is better"
          WRITE (*,*) "  Do you want to abort ? (Y/N)"
          REP = "Y"
          IF (REP(1:1) == C1RNO) THEN
             WRITE (*,*) "Take care!!!" 
          ELSE
             WRITE (*,*) "Same player try again..."          
             STOP
          END IF
       END IF
       RF%LAT = 0.0_JPRB                 
    ELSE IF (NT == 90.0_JPRB) THEN        ! Avec Pole N : StereoP N
       RF%LAT = NT
    ELSE IF (ST == -90.0_JPRB) THEN       ! Avec Pole S : StereoP S
       RF%LAT = ST
    ELSE                             ! Sinon Lambert
       RF%LAT = ((ST+NT)/2.0_JPRB)
       ! Lambert pres equa  => Mercator sauf si NT ou |ST| hors de [0,70B0] 
       IF ((ABS(RF%LAT) < 20.0_JPRB).AND.(NT <= 70._JPRB).AND.(ST >= -70._JPRB)) THEN
          IF (LOTOTMP) THEN
             REP = C1YES  
          ELSE             
             WRITE (*,*) "Lambert projection with REF Latitude near Equator :"
             WRITE (*,*) " -It's better to choose Mercator projection,"
             WRITE (*,*) "  Do you want to change to Mercator projection ? (Y/N)"
             READ (*,*) REP
          END IF
          IF (REP(1:1) == C1RNO) THEN
             WRITE (*,*) "-OK you leave in Lambert projection"
          ELSE
             WRITE (*,*) "-Projection Near Equator => I Change to Mercator"
             RF%LAT = 0.0_JPRB ! Mercator
          END IF
       END IF
       IF (ABS(RF%LAT) > 70.0_JPRB) THEN
          IF (LOTOTMP) THEN
             REP = C1YES  
          ELSE          
             WRITE (*,*) "Lambert projection with REF Latitude near Pole :"
             WRITE (*,*) " -It's better to choose StereoPolar projection,"
             WRITE (*,*) "  Do you want to change to StereoPolar projection ? (Y/N)"
             READ (*,*) REP
          END IF
          IF (REP(1:1) == C1RNO) THEN
             WRITE (*,*) "-OK you leave in Lambert projection "
          ELSE
             WRITE (*,*) "-Projection Near Pole => I Change to StereoP"
             RF%LAT = SIGN(90.0_JPRB,RF%LAT) ! Lambert pres Pole : Stereo P.
          END IF
       END IF
    END IF
    !
    ! Longitude
    !
    IF (WT == ET) THEN  
       WRITE (*,*) "LAMBERT is not possible to use (West = East)!"  ! Pas de Lambert possible
       IF (ABS(RF%LAT) < 90.0_JPRB/2.0_JPRB)THEN
          WRITE (*,*) "=> Automatic change to Mercator"  ! Mercator
          RF%LAT = 0.0_JPRB
       ELSE                                 
          WRITE (*,*) "=> Automatic change to StereoPolar"  ! Stereo Pol (N ou S)
          RF%LAT=SIGN(90.0_JPRB,RF%LAT)
       END IF
       MODIF = 180.0_JPRB
    ELSE IF (WT>ET) THEN
       MODIF = 180.0_JPRB
    ELSE
       MODIF = 0.0_JPRB
    END IF
    MODIF  = SIGN(MODIF,ABS(ET)-WT)
    RF%LON = MODIF+((WT+ET)/2.0_JPRB)
    RF     = ANGLE_DOMAIN(RF)
  END FUNCTION DETER_REF

  FUNCTION XY_MAXI(MX) RESULT (XYMX)
    TYPE (XY)                                                :: XYMX
    TYPE (XY), DIMENSION(:), INTENT(IN)                      :: MX  

    XYMX%X = MAXVAL(MX(:)%X)
    XYMX%Y = MAXVAL(MX(:)%Y)            
  END FUNCTION XY_MAXI

  FUNCTION XY_MINI(MI) RESULT (XYMI)
    TYPE (XY)                                                :: XYMI
    TYPE (XY), DIMENSION(:), INTENT(IN)                      :: MI 

    XYMI%X = MINVAL(MI(:)%X)
    XYMI%Y = MINVAL(MI(:)%Y)
  END FUNCTION XY_MINI
END MODULE DOMOLALO_MOD

