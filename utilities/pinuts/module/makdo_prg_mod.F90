MODULE MAKDO_MOD
  !
  !Version 2008.0414 JD Gril
  !
#include "mykind.h"
  !
  USE PARKIND1, ONLY : JPIM, JPRB
  USE CONSTANTES_STANDART
  USE NEW_TYPES
  USE EGGX_TOOLS, ONLY: FILL_EGGVAR, OUTEGGX, MAX_INDEXES, TRUNCA
  USE CADRE_FA
  USE EGGPACK, ONLY : NBPTS, PARAM_PROJ, XY, REF_DATAS, LATLON_TO_XY, XY_TO_LATLON
  USE EGGANGLES, ONLY : LOLA, ANGLE_DOMAIN, LOLAR, LOLAD
  USE STRING_CONVERT, ONLY : NAME_FILE
  USE DEBUG_MOD, ONLY : OPEN_DEBUG, CLOSE_DEBUG, FREE_FILEID
  USE NAMLIST, ONLY : OUT_NAM

  IMPLICIT NONE


CONTAINS 

  INTEGER(KIND=JPIM) FUNCTION MAKDOM (NARG) RESULT (IRROR)

    INTEGER(KIND=JPIM), INTENT(IN)                                          :: NARG

    TYPE(EGGXVAR)                                              :: VAREGGI
    TYPE(VALOUTEGGX)                                           :: DAOUEG
    TYPE (LOLA)                                                :: REF, CENTER, SW, NE
    TYPE(DELTA)                                                :: PDL
    INTEGER(KIND=JPIM)                                         :: IN, &
         NROTEQ, KGIVO, KSOTRP, NDLUN, NDLUX, NDGUN, NDGUX
    REAL(KIND=JPRB)                                            :: ERPK  
    CHARACTER(LEN=LENNF)                                       :: CI
    CHARACTER(LEN=1)                                           :: CTYT
    LOGICAL                                                    :: LMRT


    NAMELIST /NAML/ LMRT, REF, CENTER, SW, NE, PDL, NDLUN, NDLUX, NDGUN, NDGUX, CTYT
    
    NROTEQ = -1_JPIM
    KGIVO  =  0_JPIM
    KSOTRP =  0_JPIM
    IN    = FREE_FILEID(10_JPIM)
    IRROR = INIT_NAM(LMRT,REF,CENTER,SW,NE,PDL,NDLUN,NDLUX,NDGUN,NDGUX,CTYT)
    IF (IRROR < 0_JPIM) RETURN

    SELECT CASE (NARG)
    CASE (1_JPIM)
       !******************************
       !****** BATCH       MODE ******
       !******************************
       CALL GETARG(1_JPIM,CI)
       WRITE (*,*) 
       WRITE (*,*) '*******************************'
       WRITE (*,*) '* INPUT FILE :                *'
       WRITE (*,*) '* ',TRIM(CI)
       WRITE (*,*) '*                             *'
       WRITE (*,*) '*******************************'
       OPEN(IN,FILE=CI,ACTION='READ',STATUS='OLD',IOSTAT=IRROR)
       IF (IRROR == 0_JPIM) THEN
          !****** TEST FIC=NAMELIST *****
          WRITE (*,*) '==> NAMELIST file ',TRIM(CI),' opened'
          READ(IN,NAML,IOSTAT=IRROR)
          IF (IRROR == 0_JPIM) THEN
             !****** YES  FIC=NAMELIST *****
             WRITE (*,*) '==> NAMELIST file ',TRIM(CI),' readed'
             CLOSE(IN)
             !****** ARE DATAS VALID ? *****
             IRROR = VALID_INPUT(LMRT,REF,CENTER,SW,NE,PDL,NDLUN,NDLUX,NDGUN,NDGUX) 
             IF (IRROR /= 0_JPIM) THEN
                !****** DATAS NOT VALID ! *****
                WRITE (*,*) '==> Error in input datas :'
                IRROR=-4_JPIM
                RETURN
             END IF
             !****** DATAS ARE VALID ! *****            
             IF (LMRT) NROTEQ=-2_JPIM
             VAREGGI = FILL_EGGVAR(NROTEQ,REF,CENTER,SW,NE,ERPK,PDL,KGIVO,KSOTRP,NDLUN,NDLUX,NDGUN,NDGUX)
          ELSE
             !****** NO,FIC=NAMELIST *****
             WRITE (*,*) '==> ',TRIM(CI),' is not a NAMELIST file !'                 
             CLOSE(IN) 
             IRROR=-2_JPIM
             RETURN
          END IF
       ELSE
          !****** FORTRAN OPEN FAILED *****
          WRITE (*,*) '==> file ',TRIM(CI),' IMPOSSIBLE A OUVRIR'
          IRROR=-1_JPIM
          RETURN
       END IF
    CASE (8_JPIM,9_JPIM)
       CI ='CMD_LINE'
       ! to do 
       WRITE (*,*) '==> NOT YET DONE !'
       IRROR=-1_JPIM
       RETURN
    CASE default
       !******************************
       !****** INTERACTIVE MODE ******
       !******************************
       CI      = 'INTERACTIVE_MODE'
       VAREGGI = USER_FILL(IRROR,CTYT)
       IF (IRROR < 0_JPIM) THEN
          WRITE (*,*) '==> ABORTED by USER'
          RETURN
       END IF
    END SELECT
    DAOUEG = OUTEGGX(VAREGGI)
    IRROR  = OUT_NAM(CI, DAOUEG, CTYT)    
  END FUNCTION MAKDOM

  FUNCTION USER_FILL (ERR_CODE,CTYPTR) RESULT (VAREGG)
    TYPE(EGGXVAR)                                            :: VAREGG
    INTEGER(KIND=JPIM), INTENT(INOUT)                        :: ERR_CODE
    CHARACTER(LEN=1), INTENT(OUT)                            :: CTYPTR
 
    TYPE(TRUNC)                                    :: TRC
    TYPE(NBPTS)                                    :: NBP_CIE
    TYPE(LOLA)                                     :: REF, CEN, SW, NE, CPRIM  
    TYPE (PARAM_PROJ)                              :: PARAPRJ
    TYPE (XY)                                      :: XY_CEN, XY_SW, XY_NE
    INTEGER(KIND=JPIM)                             :: NDLUN, NDLUX, NDGUN, NDGUX, NROTEQ

    INTEGER(KIND=JPIM), DIMENSION(1:4)             :: IREP
    TYPE(DELTA)                                    :: PDL
    TYPE(NBPTS)                                    :: NBP
    REAL(KIND=JPRB)                                :: MODIF
 
    CHARACTER(LEN=1)                               :: RETY
    INTEGER(KIND=JPIM), DIMENSION(1:4)             :: PTA
    CHARACTER(LEN=23), DIMENSION(1:4), PARAMETER   :: PT = (/'Polar Stereographic    ',&
         'Lambert Conic Conform  ',&
         'Mercator               ',&
         'Mercator Rotated Tilted'/)
    LOGICAL                                        :: LMRT
   
    REAL(KIND=JPRB)                                :: TPI


    NROTEQ = -1_JPIM
    TPI    = FPI()
    MAIN: DO 
       IREP(:) = 0
       WRITE (*,*) '--1-- Enter Localization area : Center (1) or Corners (2) :'
       READ (*,*) IREP(1)
       SELECT CASE (IREP(1))
       CASE (1)
          WRITE (*,*) "--1-----> You've choosen CENTER, then indicate coordinates : "
          WRITE (*,*) '--2-- Enter CENTER (in degrees)    a) LONgitude :'
          READ  (*,*) CPRIM%LON 
          WRITE (*,*) '                                   b) LATitude  :'
          READ  (*,*) CPRIM%LAT
       CASE (2)
          WRITE (*,*) "--1-----> You've choosen SW & NE Corners, then indicate coordinates : "            
          WRITE (*,*) '--2-- Enter SW point (in degrees)  a) LONgitude :'
          READ  (*,*) SW%LON 
          WRITE (*,*) '                                   b) LATitude  :'
          READ  (*,*) SW%LAT 
          WRITE (*,*) '--2-- Enter NE point (in degrees)  a) LONgitude :'
          READ  (*,*) NE%LON 
          WRITE (*,*) '                                   b) LATitude  :'
          READ  (*,*) NE%LAT
          SW = ANGLE_DOMAIN(SW)
          NE = ANGLE_DOMAIN(NE)
          IF (SW%LON >= NE%LON) THEN  
             MODIF = 180.0_JPRB         
          ELSE
             MODIF = 0.0_JPRB
          END IF
          MODIF  = SIGN(MODIF,ABS(NE%LON)-SW%LON)
          CPRIM%LON = MODIF+((SW%LON+NE%LON)/2.0_JPRB)
          CPRIM%LAT = (SW%LAT+NE%LAT)/2.0_JPRB
       CASE DEFAULT
          CYCLE MAIN         
       END SELECT
       CPRIM = ANGLE_DOMAIN(CPRIM)
       PTA(2) = 4 
       IF (ABS(CPRIM%LAT) > 70) THEN
          ! St Polaire   
          PTA(1) = 1
          PTA(3) = 2
          PTA(4) = 3
       ELSE IF (ABS(CPRIM%LAT) > 20) THEN
          ! Lambert
          PTA(1) = 2 
          PTA(3) = 1
          PTA(4) = 3
       ELSE 
          ! Mercator
          PTA(1) = 3 
          PTA(3) = 1
          PTA(4) = 2
       END IF
       PJ : DO
          LMRT=.FALSE.
          WRITE (*,*) '--3-- Select your projection (ranked from the most to the least suitable) :'
          WRITE (*,*) '--3-- 1) ',PT(PTA(1))
          WRITE (*,*) '--3-- 2) ',PT(PTA(2))
          WRITE (*,*) '--3-- 3) ',PT(PTA(3))
          WRITE (*,*) '--3-- 4) ',PT(PTA(4))
          READ  (*,*) IREP(2)
          SELECT CASE (PTA(IREP(2)))
          CASE (1) ! stp
             WRITE (*,*) "--3-----> You've choosen ", PT(PTA(IREP(2)))
             WRITE (*,*) '--4-- Enter REFerence (in degrees) a) LONgitude :'
             READ  (*,*) REF%LON
             REF%LAT = 90.0
          CASE (2) ! l
             WRITE (*,*) "--3-----> You've choosen ", PT(PTA(IREP(2)))
             WRITE (*,*) '--4-- Enter REFerence (in degrees) a) LONgitude :'
             READ  (*,*) REF%LON
             WRITE (*,*) '                                   b) LATitude  :'
             READ  (*,*) REF%LAT
          CASE (3,4) ! m,mrt
             WRITE (*,*) "--3-----> You've choosen ", PT(PTA(IREP(2)))
             WRITE (*,*) '--4-- Enter REFerence (in degrees) a) LONgitude :'
             READ  (*,*) REF%LON
             REF%LAT = 0.0 
             IF (PTA(IREP(2)) == 4) LMRT=.TRUE.
          CASE DEFAULT
             CYCLE PJ
          END SELECT
          REF = ANGLE_DOMAIN(REF)
          WRITE(*,"('--4-----> =============================================')")
          WRITE(*,"('--4-----> Coordonnees en Degres du point de reference :')")
          WRITE(*,"('--4-----> =============================================')")
          WRITE(*,"('--4----->  REF%LON = ',G17.10,3X,'REF%LAT = ',G17.10)") REF
          IF (IREP(1) == 2) THEN
             ! calcul du centre
             IF (PTA(IREP(2)) == 4) THEN
                PARAPRJ  = REF_DATAS(REF,RA,CPRIM,.TRUE.)
             ELSE
                PARAPRJ  = REF_DATAS(REF,RA)
             END IF
             XY_SW    = LATLON_TO_XY(LOLAR(SW),PARAPRJ,TPI)
             XY_NE    = LATLON_TO_XY(LOLAR(NE),PARAPRJ,TPI)
             XY_CEN%X = (XY_SW%X+XY_NE%X)/2.0_JPRB
             XY_CEN%Y = (XY_SW%Y+XY_NE%Y)/2.0_JPRB 
             CEN     = ANGLE_DOMAIN(LOLAD(XY_TO_LATLON(XY_CEN,PARAPRJ,TPI)),TPI,'-+',CDEGR)
          ELSE
             CEN     = CPRIM
          END IF
          WRITE(*,"('--4-----> =============================================')")
          WRITE(*,"('--4-----> Coordonnees en Degres du centre recalculees :')")
          WRITE(*,"('--4-----> =============================================')")
          WRITE(*,"('--4----->  CEN%LON = ',G17.10,3X,'CEN%LAT = ',G17.10)") CEN
          XYBN : DO  
             IF (IREP(1) == 2) THEN

                WRITE (*,*) '--5-- Select Resolution (1) or Number of Points (2) :'
                READ (*,*) IREP(3)
                SELECT CASE (IREP(3))
                CASE (1)
                   WRITE (*,*) '--5-- Enter RESOLUTION (in meters) a) ZONAL :'
                   READ  (*,*) PDL%ONX
                   WRITE (*,*) '                                   b) MERIDIEN :'
                   READ  (*,*) PDL%ONY
                   NBP%ONX = INT(((XY_NE%X - XY_SW%X)/PDL%ONX)+1,JPIM)
                   NBP%ONY = INT(((XY_NE%Y - XY_SW%Y)/PDL%ONY)+1,JPIM)
                CASE (2)
                   WRITE (*,*) '--5-- Enter Number of Points a) ZONAL :'
                   READ  (*,*) NBP%ONX
                   WRITE (*,*) '                                   b) MERIDIEN :'
                   READ  (*,*) NBP%ONY
                   PDL%ONX = (XY_NE%X - XY_SW%X)/NBP%ONX
                   PDL%ONY = (XY_NE%Y - XY_SW%Y)/NBP%ONY
                CASE DEFAULT
                   CYCLE XYBN        
                END SELECT
             ELSE
                WRITE (*,*) '--5-- Enter RESOLUTION (in meters) a) ZONAL :'
                READ  (*,*) PDL%ONX
                WRITE (*,*) '                                   b) MERIDIEN :'
                READ  (*,*) PDL%ONY
                WRITE (*,*) '--5-- Enter Number of Points a) ZONAL :'
                READ  (*,*) NBP%ONX
                WRITE (*,*) '                                   b) MERIDIEN :'
                READ  (*,*) NBP%ONY
             END IF
             TRUNCAT : DO
             WRITE (*,*) '--5-- Enter TRUNCATION TYPE -Quadratic / Linear- (Q/L) :'
                READ  (*,*) CTYPTR
                IF ((CTYPTR.EQ.'Q').OR.(CTYPTR.EQ.'q').OR.(CTYPTR.EQ.'L').OR.(CTYPTR.EQ.'l')) EXIT TRUNCAT
             END DO TRUNCAT
             NBP_CIE = MAX_INDEXES(NBP,.TRUE.)
             TRC     = TRUNCA(NBP_CIE,CTYPTR)
             WRITE(*,"('--5-----> ==============================================================')")
             WRITE(*,"('--5-----> Valeurs NDLON,NDGL,ND.UN,ND.UX,NMSMAX,NSMAX,PDELX,PDELY      :')")
             WRITE(*,"('--5-----> ==============================================================')")
             WRITE(*,"('--5-----> NDLUN =      1  NDLUX = ',I6,'  NDLON = ',I6,' NMSMAX = ',I6)") NBP%ONX, NBP_CIE%ONX, TRC%NMSMAX
             WRITE(*,"('--5-----> NDGUN =      1  NDGUX = ',I6,'  NDGL  = ',I6,' NSMAX  = ',I6)") NBP%ONY, NBP_CIE%ONY, TRC%NSMAX
             WRITE(*,"('--5-----> PDELX = ',F8.1,'                PDELY = ',F8.1)") PDL%ONX, PDL%ONY
             WRITE(*,"('--5-----> ==============================================================')")
             WRITE (*,*) 'Retry resolution-number of points - part 5 (O/N) ? :'
             READ (*,*) RETY              
             IF (RETY == C1RNO) EXIT XYBN              
          END DO XYBN
          NDLUN  = 1_JPIM
          NDLUX  = NBP%ONX
          NDGUN  = 1_JPIM
          NDGUX  = NBP%ONY
          WRITE (*,*) 'Retry projection type - part 3 (O/N) ? :'
          READ (*,*) RETY              
          IF (RETY == C1RNO) EXIT PJ         
       END DO PJ
       ERR_CODE = VALID_INPUT(LMRT,REF,CEN,SW,NE,PDL,NDLUN,NDLUX,NDGUN,NDGUX) 
       IF (ERR_CODE /= 0_JPIM) WRITE (*,*) '==> Error in input datas :'
       WRITE (*,*) 'Retry from beginning - part 1 (O/N) ? :'
       READ (*,*) RETY              
       IF (RETY == C1RNO) EXIT MAIN
    END DO MAIN
    ! ERPK=0, KGVI0=0, KSOTRP=0
    IF (LMRT) NROTEQ=-2_JPIM
    VAREGG = FILL_EGGVAR(NROTEQ,REF,CEN,SW,NE,0._JPRB,PDL,0_JPIM,0_JPIM,NDLUN,NDLUX,NDGUN,NDGUX)    
  END FUNCTION USER_FILL

  FUNCTION INIT_NAM(LMRT,REF,CENTER,SW,NE,PDL,NDLUN,NDLUX,NDGUN,NDGUX,CTYT) RESULT (IRE)
    INTEGER(KIND=JPIM)                                       :: IRE
    INTEGER(KIND=JPIM),INTENT(INOUT)                         :: NDLUN, NDLUX, NDGUN, NDGUX
    TYPE(DELTA),INTENT(INOUT)                                :: PDL
    TYPE(LOLA),INTENT(INOUT)                                 :: REF, CENTER, SW, NE
    CHARACTER(LEN=1),INTENT(INOUT)                           :: CTYT
    LOGICAL,INTENT(INOUT)                                    :: LMRT

    LMRT       = .FALSE.
    REF%LON    = -999._JPRB
    REF%LAT    = -999._JPRB
    CENTER%LON = -999._JPRB
    CENTER%LAT = -999._JPRB
    SW%LON     = -999._JPRB
    SW%LAT     = -999._JPRB
    NE%LON     = -999._JPRB
    NE%LAT     = -999._JPRB
    PDL%ONX    = -999._JPRB
    PDL%ONY    = -999._JPRB
    NDLUN      = 9999999_JPIM
    NDGUN      = 9999999_JPIM
    NDLUX      = 9999999_JPIM
    NDGUX      = 9999999_JPIM
    CTYT       ='Q'

    IRE        = 0_JPIM
  END FUNCTION INIT_NAM

  FUNCTION VALID_INPUT(LMRT,REF,CENTER,SW,NE,PDL,NDLUN,NDLUX,NDGUN,NDGUX) RESULT (ERC)
    INTEGER(KIND=JPIM)                                       :: ERC   
    INTEGER(KIND=JPIM)                                       :: NDLUN, NDLUX, NDGUN, NDGUX
    TYPE(DELTA)                                              :: PDL
    TYPE(LOLA)                                               :: REF, CENTER, SW, NE
    LOGICAL                                                  :: LMRT

    REAL(KIND=JPRB)                                :: TPI

    TPI    = FPI()
    REF    = ANGLE_DOMAIN(LOLAR(REF),TPI,'-+','R')
    CENTER = ANGLE_DOMAIN(LOLAR(CENTER),TPI,'-+','R')
    SW     = ANGLE_DOMAIN(LOLAR(SW),TPI,'-+','R')
    NE     = ANGLE_DOMAIN(LOLAR(NE),TPI,'-+','R')
    ! To Do
    ERC    = 0_JPIM
  END FUNCTION VALID_INPUT

END MODULE MAKDO_MOD
