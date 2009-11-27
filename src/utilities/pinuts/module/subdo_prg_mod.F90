MODULE SUBDO_MOD
  !
  !Version 2008.0911 JD Gril
  !
#include "mykind.h"
  !
  ! Usage : subdo [(namelist_ref|File) [namelist_def]]
  !         names of namelist are NAML for namelist_ref
  !         and NAMI for namelist_def
  !
  USE PARKIND1, ONLY : JPIM, JPRB
  USE CONSTANTES_STANDART, ONLY : C1RNO, RA, LNSTR, LENNF, FPI
  USE NEW_TYPES, ONLY : EGGXVAR, VALOUTEGGX, DELTA, FACAD
  USE EGGX_TOOLS, ONLY: FILL_EGGVAR, OUTEGGX
  USE CADRE_FA, ONLY: DATA_FA_CAD, FRMFA
  USE EGGPACK, ONLY : NBPTS, PARAM_PROJ, XY, REF_DATAS, LATLON_TO_XY, XY_TO_LATLON, XY_NEW_TO_STD_ORIGIN, XY_STD_TO_NEW_ORIGIN
  USE EGGANGLES, ONLY : LOLA, ANGLE_DOMAIN, LOLAR, LOLAD
  USE DOMAIN_MOD, ONLY : LIMIT, CLOSER
  USE STRING_CONVERT, ONLY : NAME_FILE
  USE DEBUG_MOD, ONLY : OPEN_DEBUG, CLOSE_DEBUG, FREE_FILEID
  USE NAMLIST, ONLY : OUT_NAM

  IMPLICIT NONE

  INTERFACE READ_D
     MODULE PROCEDURE READ_D_I, READ_D_R, READ_D_C 
  END INTERFACE

CONTAINS 

  INTEGER(KIND=JPIM) FUNCTION SUBDO (NARG) RESULT (IRROR)
    INTEGER(KIND=JPIM), INTENT(IN)                                          :: NARG

    INTEGER(KIND=JPIM)                                         :: IN, IR, IRF, IREP, IRC, &
         NROTEQ, KGIVO, KSOTRP, NDLUN, NDLUX, NDGUN, NDGUX
    REAL(KIND=JPRB)                                            :: ERPK
    TYPE(FACAD)                                                :: ICAD
    TYPE(EGGXVAR)                                              :: VAREGGI
    TYPE(VALOUTEGGX)                                           :: DAOUEG_I  
    TYPE(DELTA)                                                :: PDL,PDLI
    TYPE(LOLA)                                                 :: REF,CENTER,SW,NE,CENI
    TYPE(PARAM_PROJ)                                           :: P_P
    CHARACTER(LEN=2),DIMENSION(1:7),PARAMETER                  :: ERRC = (/ '-5', '-4', '-3', '-2', '-1', ' 0', ' 1' /)
    TYPE(NBPTS)                                                :: NBPI
    CHARACTER(LEN=LENNF)                                       :: CI
    LOGICAL                                                    :: FLGF, LMRT
    !
    ! A cause du compilateur hp jusqu a la version 2.5.3
    ! ou il faut utiliser le getarg de la lib77 (avec +U77)
    !
    _EXTERN1_(IARGC, GETARG)

    NAMELIST /NAML/ NROTEQ, REF, CENTER, SW, NE, ERPK, PDL, KGIVO, KSOTRP, NDLUN, NDLUX, NDGUN, NDGUX

    FLGF = .FALSE.    
    IN    = FREE_FILEID(10_JPIM)
    IRROR = INIT_NAM(NROTEQ, REF, CENTER, SW, NE, ERPK, PDL, KGIVO, KSOTRP, NDLUN, NDLUX, NDGUN, NDGUX)
    IF (IRROR < 0_JPIM) RETURN

    SELECT CASE (NARG)
    CASE (0_JPIM)       
       !******************************
       !****** INTERACTIVE MODE ******
       !******************************
       WRITE (*,*)
       WRITE (*,*)
       WRITE (*,*) "************************************"
       WRITE (*,*) "*  Definition of  parent domain :  *"
       WRITE (*,*) "************************************"
       WRITE (*,*) 
       CI      = 'INTERACTIVE_MODE'
       VAREGGI = USER_FILL(NROTEQ,REF,CENTER,SW,NE,ERPK,PDL,KGIVO,KSOTRP,NDLUN,NDLUX,NDGUN,NDGUX)
       IF (VAREGGI%PARAP%NROTEQ == -9999999_JPIM) THEN
          WRITE (*,*) '==> ABORTED by USER'
          IRROR=-1_JPIM
          RETURN
       END IF
    CASE (1_JPIM,2_JPIM)      
       !******************************
       !****** BATCH       MODE ******
       !******************************
       CALL GETARG(1_JPIM,CI)
       IF (INDEX(TRIM(CI),'-') == 1)  THEN
          WRITE (*,*) "==> Usage : subdo [(namelist_ref|File_ref) [namelist_def]]"
          WRITE (*,*) "            names of namelist are NAML for namelist_ref"
          WRITE (*,*) "            and NAMI for namelist_def"
          WRITE (*,*) "            NAMELIST /NAML/ NROTEQ, REF, CENTER, SW, NE,&
                                   & ERPK, PDL, KGIVO, KSOTRP, NDLUN, NDLUX, NDGUN, NDGUX"
          WRITE (*,*) "            NAMELIST /NAMI/ CENI, PDLI, NBPI, LIN, LSG, LRP, LISO"          
          IRROR = 0
          RETURN
       ELSE
          WRITE (*,*)
          WRITE (*,*)
          WRITE (*,*) "************************************"
          WRITE (*,*) "*  Definition of  parent domain :  *"
          WRITE (*,*) "************************************"
          WRITE (*,*) 
          WRITE (*,*) '*******************************'
          WRITE (*,*) '* INPUT FILE :                *'
          WRITE (*,*) '* ',TRIM(CI)
          WRITE (*,*) '*                             *'
          WRITE (*,*) '*******************************'
          OPEN(IN,FILE=CI,ACTION='READ',STATUS='OLD',IOSTAT=IRF)
          IF (IRF == 0_JPIM) THEN
             !****** TEST FIC=NAMELIST *****
             WRITE (*,*) '==> NAMELIST file ',TRIM(CI),' opened'
             READ(IN,NAML,IOSTAT=IR)
             IF (IR == 0_JPIM) THEN
                !****** YES  FIC=NAMELIST *****
                WRITE (*,*) '==> NAMELIST file ',TRIM(CI),' readed'
                CLOSE(IN)
                !****** ARE DATAS VALID ? *****
                IRC = VALID_INPUT(NROTEQ,REF,CENTER,SW,NE,ERPK,PDL,KGIVO,KSOTRP,NDLUN,NDLUX,NDGUN,NDGUX,2_JPIM) 
                IF (IRC /= 0_JPIM) THEN
                   !****** DATAS NOT VALID ! *****
                   WRITE (*,*) '==> Error in input datas :'
                   WRITE (*,*) ERRC(IRC+6)
                   !Don't do convert
                   IRROR = -1_JPIM
                   RETURN
                END IF
                !****** DATAS ARE VALID ! *****
                VAREGGI = FILL_EGGVAR(NROTEQ,REF,CENTER,SW,NE,ERPK,PDL,KGIVO,KSOTRP,NDLUN,NDLUX,NDGUN,NDGUX)
             ELSE
                !****** NO, TEST FIC=FAFILE ***** 
                WRITE (*,*) '==> ',TRIM(CI),' is not a NAMELIST file : I try ...'
                CLOSE(IN)  
                WRITE (*,*) '==> ALADIN file ',TRIM(CI),' opened'
                CALL FANERG(2_JPIM)
                CALL DATA_FA_CAD(IREP, IN, CI, ICAD, FLGF)
                WRITE (*,*) '==> ALADIN file ',TRIM(CI),' readed'
                IF (IREP /= 0_JPIM) THEN
                   !****** NO, WRONG FILE TYPE ***** 
                   WRITE (*,*) '==> file ',TRIM(CI),' MAUVAIS type de fichier'
                   IRROR = -1_JPIM
                   RETURN
                END IF
                !****** YES, FIC = FA FILE ***** 
                VAREGGI = ICAD%VAREGG
                IF(FRMFA(IN,FLGF)) THEN
                   PRINT *,"retour vrai et FLGF = ",FLGF
                ELSE
                   PRINT *,"retour faux et FLGF = ",FLGF
                ENDIF
             END IF
          ELSE
             !****** FORTRAN OPEN FAILED *****
             WRITE (*,*) '==> file ',TRIM(CI),' IMPOSSIBLE A OUVRIR'
          END IF
       END IF
    CASE default
       WRITE (*,*) "==> Usage : subdo [(namelist_ref|File_ref) [namelist_def]]"
       WRITE (*,*) "            names of namelist are NAML for namelist_ref"
       WRITE (*,*) "            and NAMI for namelist_def"
       WRITE (*,*) "            NAMELIST /NAML/ NROTEQ, REF, CENTER, SW, NE,&
                                & ERPK, PDL, KGIVO, KSOTRP, NDLUN, NDLUX, NDGUN, NDGUX"
       WRITE (*,*) "            NAMELIST /NAMI/ CENI, PDLI, NBPI, LIN, LSG, LRP, LISO" 
       IRROR = -1
       RETURN
    END SELECT

    DAOUEG_I = OUTEGGX(VAREGGI)
    LMRT     = DAOUEG_I%VAREGG%PARAP%NROTEQ == -2_JPIM
    CENI     = ANGLE_DOMAIN(LOLAD(DAOUEG_I%VAREGG%PARAG%CEN))
    P_P      = REF_DATAS (ANGLE_DOMAIN(LOLAD(DAOUEG_I%VAREGG%PARAG%REF)),RA,CENI,LMRT)
    PDLI     = DAOUEG_I%VAREGG%PARAG%EDEL
    NBPI%ONX = DAOUEG_I%VAREGG%INDICES%NDLUX-DAOUEG_I%VAREGG%INDICES%NDLUN+1
    NBPI%ONY = DAOUEG_I%VAREGG%INDICES%NDGUX-DAOUEG_I%VAREGG%INDICES%NDGUN+1

    WRITE (*,*) "======================================================================="
    print *, "1,1",LOLAD(DAOUEG_I%PGE(1,1))
    print *, "C",LOLAD(DAOUEG_I%PGE(((NBPI%ONX+1)/2),((NBPI%ONY+1)/2)))
    print *, "C+1",LOLAD(DAOUEG_I%PGE(((NBPI%ONX+1)/2)+1,((NBPI%ONY+1)/2)+1))
    print *, "C+2",LOLAD(DAOUEG_I%PGE(((NBPI%ONX+1)/2)+2,((NBPI%ONY+1)/2)+2))
    print *, LOLAD(DAOUEG_I%PGE(DAOUEG_I%VAREGG%INDICES%NDLUX,DAOUEG_I%VAREGG%INDICES%NDGUX))
    print *, (NBPI%ONX+1)/2,(NBPI%ONY+1)/2
    print *, "P_P",P_P

    WRITE (*,*) "======================================================================="

    WRITE (*,*)
    WRITE (*,*)
    WRITE (*,*) "************************************"
    WRITE (*,*) "*  Definition of  'sub' domain :   *"
    WRITE (*,*) "************************************"
    IF (NARG == 2_JPIM) THEN

       CALL GETARG(2_JPIM,CI)

       IRROR = FILL_SUBDOM(P_P,CENI,PDLI,NBPI,CI)

       IRROR=IRF*10000+IR*100+IRROR   
    ELSE
       ! interactive subdom def 
       IRROR = FILL_SUBDOM(P_P,CENI,PDLI,NBPI)
    ENDIF
    IF (IRROR < 0_JPIM) RETURN
    WRITE (*,*)
    WRITE (*,*)
    WRITE (*,*) "************************************"
    WRITE (*,*) "*  Results for    'sub' domain :   *"
    WRITE (*,*) "************************************"
    WRITE (*,*) "Reference point     : ",LOLAD(P_P%REF_PT)
    WRITE (*,*) "Type de projection  : ",P_P%TYPE_PJ   
    WRITE (*,*) "Center of Subdomain : ",CENI
    WRITE (*,*) "Number of point     : ",NBPI
    WRITE (*,*) "Resolution (m)      : ",PDLI
  END FUNCTION SUBDO

  FUNCTION FILL_SUBDOM(P_PJ,CEN,PDL,NBP,CI) RESULT (IRE)
    INTEGER(KIND=JPIM)                                       :: IRE
    TYPE(PARAM_PROJ), INTENT(IN)                             :: P_PJ
    TYPE(LOLA), INTENT(INOUT)                                :: CEN
    TYPE(DELTA), INTENT(INOUT)                               :: PDL
    TYPE(NBPTS), INTENT(INOUT)                               :: NBP
    CHARACTER(LEN=LENNF), INTENT(IN), OPTIONAL               :: CI
    CHARACTER(LEN=1)                               :: CREP 
    TYPE(LOLA)                                     :: P_CEN,CENI
    TYPE(DELTA)                                    :: P_PDL,PDLI,PDLT
    TYPE(NBPTS)                                    :: P_NBP,NBPI,NBPT 
    INTEGER(KIND=JPIM)                             :: IN    
    LOGICAL                                        :: LSG, LIN, LFN, LRP, LISO

    NAMELIST /NAMI/ CENI, PDLI, NBPI, LIN, LSG, LRP, LISO
    ! LIN : inner sub-domain
    ! LSG : same grid point for both domains
    ! LRP : priority to resolution (vs number of points)
    ! LISO: isotropic if inner sub domain not on same grid

    P_CEN = CEN
    P_PDL = PDL
    P_NBP = NBP
    LFN=PRESENT(CI)
    IF (LFN) THEN
       ! read namelist subdom def
       IN = FREE_FILEID(10_JPIM)
       LIN = .TRUE.
       LSG = .TRUE.
       LRP = .TRUE.  
       CENI  = CEN
       PDLI  = PDL
       NBPI  = NBP  
       WRITE (*,*) 
       WRITE (*,*) '*******************************'
       WRITE (*,*) '* INPUT FILE :                *'
       WRITE (*,*) '* ',TRIM(CI)
       WRITE (*,*) '*                             *'
       WRITE (*,*) '*******************************'
       OPEN(IN,FILE=CI,ACTION='READ',STATUS='OLD',IOSTAT=IRE)
       IF (IRE == 0_JPIM) THEN
          !****** TEST FIC=NAMELIST *****
          WRITE (*,*) '==> NAMELIST file ',TRIM(CI),' opened'
          READ(IN,NAMI,IOSTAT=IRE)
          IF (IRE == 0_JPIM) THEN
             !****** YES  FIC=NAMELIST *****
             WRITE (*,*) '==> NAMELIST file ',TRIM(CI),' readed'
             CLOSE(IN) 
          ELSE
             RETURN
          END IF
       ELSE
          RETURN
       END IF
       ! Namelist read  
       CEN  = CENI
       PDL  = PDLI
       NBP  = NBPI
       IF (LSG) THEN
          IF (P_PJ%TYPE_PJ/='W') THEN
             ! pour MRT on conserve le meme centre
             CEN = CLOSER(CEN,P_PJ,P_CEN,P_NBP,P_PDL,NBP)
             WRITE (*,*) '      > Nearest grid point on initial domain :'
             WRITE (*,*) '      > Longitude : ', CEN%LON
             WRITE (*,*) '      > Latitude  : ', CEN%LAT
          END IF
          PDL = P_PDL
          IF (LIN) THEN
             ! Limitation au parent NBP_MAX=LIMIT(P_NBP,P_CEN,P_PDL,CEN,PDL,P_PJ)
             ! avec PDL = P_PDL
             NBPT=LIMIT(P_NBP,P_CEN,P_PDL,CEN,PDL,P_PJ)
             NBP%ONX = MAX(NBPT%ONX,NBP%ONX)
             NBP%ONY = MAX(NBPT%ONY,NBP%ONY)
          END IF
       ELSE
          IF (LIN.AND.LRP) THEN
             ! Limitation au parent NBP_MAX=LIMIT(P_NBP,P_CEN,P_PDL,CEN,PDL,P_PJ)
             NBP=LIMIT(P_NBP,P_CEN,P_PDL,CEN,PDL,P_PJ)
             NBP%ONX = MAX(NBPT%ONX,NBP%ONX)
             NBP%ONY = MAX(NBPT%ONY,NBP%ONY)
          ELSE
             ! Limitation au parent PDL_MAX=LIMIT(P_NBP,P_CEN,P_PDL,CEN,NBP,P_PJ)
             PDLT=LIMIT(P_NBP,P_CEN,P_PDL,CEN,NBP,P_PJ)
             IF (LISO) THEN
                PDLT%ONX=MIN(PDLT%ONX,PDLT%ONY)
                PDLT%ONY=PDLT%ONX
             END IF
             PDL%ONX = MIN(PDL%ONX, PDLT%ONX)
             PDL%ONY = MIN(PDL%ONY, PDLT%ONY)
             IF (LISO) THEN
                PDL%ONX=MIN(PDL%ONX,PDL%ONY)
                PDL%ONY=PDL%ONX
             END IF
          END IF
       ENDIF
    ELSE 
       ! Interactive read
       IRE = -1_JPIM   
       WRITE (*,*) '--0-- Do you want same grid ? (O/N) :'
       CREP = READ_D(C1RNO)
       IF (TRIM(CREP) /= C1RNO) THEN
          LSG = .TRUE.
       ELSE
          LSG = .FALSE.
       END IF
       ERR : DO WHILE(IRE<0)
          WRITE (*,*) '--1-- Enter Number of Points       a) ZONAL :'
          NBP%ONX = READ_D(P_NBP%ONX)
          WRITE (*,*) '                                   b) MERIDIEN :'
          NBP%ONY = READ_D(P_NBP%ONY)
          CENTER : DO WHILE (P_PJ%TYPE_PJ /= 'W') ! pour MRT on conserve le meme centre
             WRITE (*,*) '--2-- Enter CENTER (in degrees)    a) LONgitude :'
             CEN%LON = READ_D(P_CEN%LON) 
             WRITE (*,*) '                                   b) LATitude  :'
             CEN%LAT = READ_D(P_CEN%LAT) 
             IF (LSG) THEN
                CEN = CLOSER(CEN,P_PJ,P_CEN,P_NBP,P_PDL,NBP)
                WRITE (*,*) '      > Nearest grid point on initial domain :'
             ELSE
                WRITE (*,*) '      > Center Values :'
             END IF
             WRITE (*,*) '      > Longitude : ', CEN%LON
             WRITE (*,*) '      > Latitude  : ', CEN%LAT
             WRITE (*,*) '--2-- Are you agree with this value ? (O/N) :' 
             CREP = READ_D(C1RNO)
             IF (TRIM(CREP) /= C1RNO) EXIT CENTER
          END DO CENTER
          WRITE (*,*) '--3-- Force domain inner parent"s one ? (O/N) :'
          CREP = READ_D(C1RNO)
          IF (TRIM(CREP) /= C1RNO) THEN
             LIN = .TRUE.
          ELSE
             LIN = .FALSE.
          END IF
          IF (LSG) THEN
             WRITE (*,*) '--4-- ZONAL    RESOLUTION (in meters) : ',P_PDL%ONX
             WRITE (*,*) '--4-- MERIDIEN RESOLUTION (in meters) : ',P_PDL%ONY
             PDL = P_PDL
             IF (LIN) THEN
                ! Limitation au parent NBP_MAX=LIMIT(P_NBP,P_CEN,P_PDL,CEN,PDL,P_PJ)
                ! avec PDL = P_PDL
                NBPT=LIMIT(P_NBP,P_CEN,P_PDL,CEN,PDL,P_PJ)
                NBP%ONX = MIN(NBPT%ONX,NBP%ONX)
                NBP%ONY = MIN(NBPT%ONY,NBP%ONY)
             END IF
          ELSE
             IF (LIN) THEN
                WRITE (*,*) '--4-- Priority to Resolution  ? (O/N) :'
                CREP = READ_D(C1RNO)
                IF (TRIM(CREP) /= C1RNO) THEN
                   WRITE (*,*) '--4-- Enter RESOLUTION (in meters) a) ZONAL :'
                   PDL%ONX = READ_D(P_PDL%ONX)
                   WRITE (*,*) '                                   b) MERIDIEN :'
                   PDL%ONY = READ_D(P_PDL%ONY)
                   ! Limitation au parent NBP_MAX=LIMIT(P_NBP,P_CEN,P_PDL,CEN,PDL,P_PJ)
                   NBPT=LIMIT(P_NBP,P_CEN,P_PDL,CEN,PDL,P_PJ)
                   NBP%ONX = MIN(NBPT%ONX,NBP%ONX)
                   NBP%ONY = MIN(NBPT%ONY,NBP%ONY)
                ELSE
                   ! Limitation au parent PDL_MAX=LIMIT(P_NBP,P_CEN,P_PDL,CEN,NBP,P_PJ)
                   PDLT=LIMIT(P_NBP,P_CEN,P_PDL,CEN,NBP,P_PJ)                   
                   WRITE (*,*) '--4-- Isotropic  ? (O/N) :'
                   CREP = READ_D(C1RNO)
                   IF (TRIM(CREP) /= C1RNO) THEN  
                      LISO=.TRUE.
                      PDLT%ONX=MIN(PDLT%ONX,PDLT%ONY)
                      PDLT%ONY=PDLT%ONX
                   END IF
                   WRITE (*,*) '--4-- Enter RESOLUTION (in meters) a) ZONAL :'
                   PDL%ONX = READ_D(PDLT%ONX)
                   WRITE (*,*) '                                   b) MERIDIEN :'
                   PDL%ONY = READ_D(PDLT%ONY)
                   PDL%ONX = MIN(PDL%ONX, PDLT%ONX)
                   PDL%ONY = MIN(PDL%ONY, PDLT%ONY)
                   IF (LISO) THEN
                      PDL%ONX=MIN(PDL%ONX,PDL%ONY)
                      PDL%ONY=PDL%ONX
                   END IF
                END IF
             END IF
          END IF
          LSG = ((PDL%ONX < 0).OR.(PDL%ONY < 0).OR.(NBP%ONX < 0).OR.(NBP%ONY < 0))
          IF (LSG) THEN
             WRITE(*,*) "Center out of parent domain and inner flag=true : not good, try again"
          ELSE
             IRE = 0
          ENDIF
       ENDDO ERR
    ENDIF
  END FUNCTION FILL_SUBDOM

  FUNCTION INIT_NAM(NROTEQ,REF,CENTER,SW,NE,ERPK,PDL,KGIVO,KSOTRP,NDLUN,NDLUX,NDGUN,NDGUX) RESULT (IRE)
    INTEGER(KIND=JPIM)                                       :: IRE
    INTEGER(KIND=JPIM),INTENT(INOUT)                         :: NROTEQ, KGIVO, KSOTRP, NDLUN, NDLUX, NDGUN, NDGUX
    REAL(KIND=JPRB),INTENT(INOUT)                            :: ERPK
    TYPE(DELTA),INTENT(INOUT)                                :: PDL
    TYPE(LOLA),INTENT(INOUT)                                 :: REF, CENTER, SW, NE

    REF%LON    = -999._JPRB
    REF%LAT    = -999._JPRB
    CENTER%LON = -999._JPRB
    CENTER%LAT = -999._JPRB
    SW%LON     = -999._JPRB
    SW%LAT     = -999._JPRB
    NE%LON     = -999._JPRB
    NE%LAT     = -999._JPRB
    ERPK       = -999._JPRB*(-1.0_JPRB)
    PDL%ONX    = -999._JPRB
    PDL%ONY    = -999._JPRB
    NROTEQ     = 9999999_JPIM
    KGIVO      = 9999999_JPIM
    KSOTRP     = 9999999_JPIM
    NDLUN      = 9999999_JPIM
    NDGUN      = 9999999_JPIM
    NDLUX      = 9999999_JPIM
    NDGUX      = 9999999_JPIM

    IRE        = 0_JPIM
  END FUNCTION INIT_NAM

  FUNCTION USER_FILL (NROTEQ,REF,CENTER,SW,NE,ERPK,PDL,KGIVO,KSOTRP,NDLUN,NDLUX,NDGUN,NDGUX) RESULT (VAREGG)
    TYPE(EGGXVAR)                                            :: VAREGG
    TYPE(LOLA)                                               :: REF, CENTER, SW, NE   
    INTEGER(KIND=JPIM)                                       :: NROTEQ, KGIVO, KSOTRP, NDLUN, NDLUX, NDGUN, NDGUX
    REAL(KIND=JPRB)                                          :: ERPK
    TYPE(DELTA)                                              :: PDL

    TYPE(NBPTS)                                    :: NBP
    INTEGER(KIND=JPIM)                             :: ERR_CODE
    CHARACTER(LEN=1)                               :: RETY, EGGTYP

    DO 
       WRITE (*,*) '--1-- Enter Old or New eggx (O/N) :'
       READ (*,*) EGGTYP
       IF (EGGTYP /= C1RNO) THEN
          NROTEQ = 0_JPIM ! OLD EGGX 
          WRITE (*,*) '--1-- Enter REFerence (in degrees) a) LONgitude :'
          READ  (*,*) REF%LON
          WRITE (*,*) '                                   b) LATitude  :'
          READ  (*,*) REF%LAT
          WRITE (*,*) '--2-- Enter SW point (in degrees)  a) LONgitude :'
          READ  (*,*) SW%LON 
          WRITE (*,*) '                                   b) LATitude  :'
          READ  (*,*) SW%LAT 
          WRITE (*,*) '--3-- Enter NE point (in degrees)  a) LONgitude :'
          READ  (*,*) NE%LON 
          WRITE (*,*) '                                   b) LATitude  :'
          READ  (*,*) NE%LAT
          WRITE (*,*) '--4-- Enter PARAMETERS of Project. a) ERPK      :'
          READ  (*,*) ERPK
          WRITE (*,*) '                                   b) KGIVO     :'
          READ  (*,*) KGIVO
          WRITE (*,*) '                                   c) KSOTRP    :'
          READ  (*,*) KSOTRP
          WRITE (*,*) '--5-- Enter first index            a) ZONAL :'
          READ  (*,*) NDLUN
          WRITE (*,*) '                                   b) MERIDIEN :'
          READ  (*,*) NDGUN 
          WRITE (*,*) '--6-- Enter last index             a) ZONAL :'
          READ  (*,*) NDLUX
          WRITE (*,*) '                                   b) MERIDIEN :'
          READ  (*,*) NDGUX   
       ELSE
          NROTEQ = -1_JPIM ! NEW EGGX
          WRITE (*,*) '--1-- Enter REFerence (in degrees) a) LONgitude :'
          READ  (*,*) REF%LON
          WRITE (*,*) '                                   b) LATitude  :'
          READ  (*,*) REF%LAT
          IF (REF%LAT == 0.0_JPRB) THEN
             WRITE (*,*) '--1-- MERCATOR ROTATED TILTED Case (O/N) :'
             READ (*,*) EGGTYP
             IF (EGGTYP /= C1RNO) NROTEQ = -2_JPIM   
          ENDIF
          WRITE (*,*) '--2-- Enter CENTER (in degrees)    a) LONgitude :'
          READ  (*,*) CENTER%LON 
          WRITE (*,*) '                                   b) LATitude  :'
          READ  (*,*) CENTER%LAT
          WRITE (*,*) '--3-- Enter RESOLUTION (in meters) a) ZONAL :'
          READ  (*,*) PDL%ONX
          WRITE (*,*) '                                   b) MERIDIEN :'
          READ  (*,*) PDL%ONY
          WRITE (*,*) '--4-- Enter Number of Points a) ZONAL :'
          READ  (*,*) NBP%ONX
          WRITE (*,*) '                                   b) MERIDIEN :'
          READ  (*,*) NBP%ONY
          NDLUN  = 1_JPIM
          NDLUX  = NBP%ONX
          NDGUN  = 1_JPIM
          NDGUX  = NBP%ONY
       END IF
       ERR_CODE = VALID_INPUT(NROTEQ,REF,CENTER,SW,NE,ERPK,PDL,KGIVO,KSOTRP,NDLUN,NDLUX,NDGUN,NDGUX,1_JPIM) 
       IF (ERR_CODE == 0_JPIM) EXIT
       WRITE (*,*) '==> Error in input datas :'
       WRITE (*,*) 'Retry (O/N) ? :'
       READ (*,*) RETY              
       IF (RETY == C1RNO) EXIT
    END DO
    IF (ERR_CODE /= 0_JPIM) NROTEQ=-9999999_JPIM
    VAREGG = FILL_EGGVAR(NROTEQ,REF,CENTER,SW,NE,ERPK,PDL,KGIVO,KSOTRP,NDLUN,NDLUX,NDGUN,NDGUX)    
  END FUNCTION USER_FILL

  FUNCTION VALID_INPUT(NROTEQ,REF,CENTER,SW,NE,ERPK,PDL,KGIVO,KSOTRP,NDLUN,NDLUX,NDGUN,NDGUX,TYP) RESULT (ERC)
    TYPE(LOLA)                                               :: REF, CENTER, SW, NE   
    INTEGER(KIND=JPIM)                                       :: NROTEQ, KGIVO, KSOTRP, NDLUN, NDLUX, NDGUN, NDGUX, TYP
    REAL(KIND=JPRB)                                          :: ERPK
    TYPE(DELTA)                                              :: PDL
    INTEGER(KIND=JPIM)                                       :: ERC

    REAL(KIND=JPRB)                                :: TPI

    TPI    = FPI()
    REF    = ANGLE_DOMAIN(LOLAR(REF),TPI,'-+','R')
    CENTER = ANGLE_DOMAIN(LOLAR(CENTER),TPI,'-+','R')
    SW     = ANGLE_DOMAIN(LOLAR(SW),TPI,'-+','R')
    NE     = ANGLE_DOMAIN(LOLAR(NE),TPI,'-+','R')
    ! To Do
    ERC    = 0_JPIM
  END FUNCTION VALID_INPUT

  FUNCTION READ_D_I(I) RESULT (IR)
    INTEGER(KIND=JPIM)        :: IR
    INTEGER(KIND=JPIM)        :: I 
    CHARACTER(LEN=LNSTR) :: OPTION 

    WRITE (*,*) " ========> DEFAULT VALUE IS : ",I,"     (Integer)"
    WRITE (*,*) " ========> To use it enter return or give a new value :"
1   READ (*,FMT="(A)",ADVANCE='NO',EOR=999) OPTION
999 IF (TRIM(OPTION)/="") THEN
       READ (OPTION,*,ERR=1) IR
    ELSE
       IR = I
    ENDIF
  END FUNCTION READ_D_I

  FUNCTION READ_D_R(U) RESULT (UR)
    REAL(KIND=JPRB)           :: UR
    REAL(KIND=JPRB)           :: U  
    CHARACTER(LEN=LNSTR) :: OPTION 

    WRITE (*,*) " ========> DEFAULT VALUE IS : ",U,"     (Real)"
    WRITE (*,*) " ========> To use it enter return or give a new value :"
1   READ (*,FMT="(A)",ADVANCE='NO',EOR=999) OPTION
999 IF (TRIM(OPTION)/="") THEN
       READ (OPTION,*,ERR=1) UR
    ELSE
       UR = U
    ENDIF
    RETURN
  END FUNCTION READ_D_R

  FUNCTION READ_D_C(C) RESULT (CR)
    CHARACTER(LEN=1)              :: CR
    CHARACTER(LEN=1)              :: C  
    CHARACTER(LEN=LNSTR) :: OPTION 

    WRITE (*,*) " ========> DEFAULT VALUE IS : ",C,"     (Character)"
    WRITE (*,*) " ========> To use it enter return or give a new value :"
1   READ (*,FMT="(A)",ADVANCE='NO',EOR=999) OPTION
999 IF (TRIM(OPTION)/="") THEN
       READ (OPTION,*,ERR=1) CR
    ELSE
       CR = C
    ENDIF
    RETURN
  END FUNCTION READ_D_C

END MODULE SUBDO_MOD

