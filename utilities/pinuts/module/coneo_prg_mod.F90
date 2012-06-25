MODULE CONEO_MOD
  !
  !Version 2008.0911 by JD GRIL
  !
#include "mykind.h"
  !
  USE PARKIND1, ONLY : JPIM, JPRB
  USE CONSTANTES_STANDART, ONLY : C1RNO, FPI, LENNF, LENCH, CFORM
  USE EGGX_TOOLS, ONLY : EGGXVAR, VALOUTEGGX, DELTA, FACAD, FILL_EGGVAR, OUTEGGX
  USE CADRE_FA, ONLY : FRMFA, CREATE_FA_CAD, DATA_FA_CAD
  USE EGGPACK, ONLY : NBPTS
  USE EGGANGLES, ONLY : LOLA, ANGLE_DOMAIN, LOLAR, LOLAD
  USE STRING_CONVERT, ONLY : NAME_FILE
  USE DEBUG_MOD, ONLY : FREE_FILEID
  USE NAMLIST, ONLY : OUT_NAM

  IMPLICIT NONE

CONTAINS

  INTEGER(KIND=JPIM) FUNCTION CONEO (NARG) RESULT (IRROR)

    INTEGER(KIND=JPIM), INTENT(IN)                                          :: NARG

    INTEGER(KIND=JPIM)                                         :: NDEB, IN, IR, IRF, IREP, IRC, I, &
         NROTEQ, KGIVO, KSOTRP, NDLUN, NDLUX, NDGUN, NDGUX, NMSMAX_Q, NSMAX_Q, NMSMAX_L, NSMAX_L
    REAL(KIND=JPRB)                                            :: ERPK
    TYPE(FACAD)                                                :: ICAD
    TYPE(EGGXVAR)                                              :: VAREGGI, VAREGGO
    TYPE(VALOUTEGGX)                                           :: DAOUEG_O, DAOUEG_I  
    TYPE(DELTA)                                                :: PDL
    TYPE(LOLA)                                                 :: REF,CENTER,SW,NE
    CHARACTER(LEN=2),DIMENSION(1:7),PARAMETER                  :: ERRC = (/ '-5', '-4', '-3', '-2', '-1', ' 0', ' 1' /)

    CHARACTER(LEN=LENNF)                                       :: CI
    LOGICAL                                                    :: FLGF, FLG_FIC
    !
    ! A cause du compilateur hp jusqu a la version 2.5.3
    ! ou il faut utiliser le getarg de la lib77 (avec +U77)
    !
    _EXTERN1_(IARGC, GETARG)

    NAMELIST /NAML/ NROTEQ, REF, CENTER, SW, NE, ERPK, PDL, KGIVO, KSOTRP, NDLUN, NDLUX, NDGUN, NDGUX, NMSMAX_Q, NSMAX_Q, &
                  & NMSMAX_L, NSMAX_L
    ! Les troncatures ne sont presentes que pour etre en accord avec le format de sortie d OUT_NAM
    IRROR= 0_JPIM
    FLGF = .FALSE.
    IN   = 10_JPIM

    IF (NARG > 0_JPIM) THEN
       NDEB = 1_JPIM
    ELSE
       NDEB = 0_JPIM
    END IF
    FIC : DO I=NDEB,NARG
       IR   = 0_JPIM
       IRF  = 0_JPIM
       IREP = 0_JPIM 
       FLG_FIC = .FALSE.
       IR = INIT_NAM(NROTEQ,REF,CENTER,SW,NE,ERPK,PDL,KGIVO,KSOTRP, &
            NDLUN,NDLUX,NDGUN,NDGUX)
       IF (NARG == 0_JPIM) THEN
          !******************************
          !****** INTERACTIVE MODE ******
          !******************************
          CI      = 'INTERACTIVE_MODE'
          VAREGGI = USER_FILL(NROTEQ,REF,CENTER,SW,NE,ERPK,PDL,KGIVO,KSOTRP,NDLUN,NDLUX,NDGUN,NDGUX)
          IF (VAREGGI%PARAP%NROTEQ == -9999999_JPIM) THEN
            WRITE (*,*) '==> ABORTED by USER'
            IRROR=-1_JPIM
            RETURN
          END IF
       ELSE
          !******************************
          !****** BATCH       MODE ******
          !******************************
          CALL GETARG(I,CI)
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
                   CYCLE FIC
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
                   CYCLE FIC
                END IF
                !****** YES, FIC = FA FILE ***** 
                VAREGGI = ICAD%VAREGG
                FLG_FIC = .TRUE.        
             END IF
          ELSE
             !****** FORTRAN OPEN FAILED *****
             WRITE (*,*) '==> file ',TRIM(CI),' IMPOSSIBLE A OUVRIR'
          END IF
       END IF
       DAOUEG_I = OUTEGGX(VAREGGI)
       IR       = OUT_NAM(CI,DAOUEG_I)
       !****** CONVERT GEOM   TYPE *****
       VAREGGO  = DAOUEG_I%VAREGG
       IF (VAREGGI%PARAP%NROTEQ < 0_JPIM) THEN
          VAREGGO%PARAP%NROTEQ = 0_JPIM
       ELSE
          VAREGGO%PARAP%NROTEQ = -1_JPIM
       END IF
       DAOUEG_O = OUTEGGX(VAREGGO)
       !****** PRINT DIFF OLD-NEW  *****
       IR       = PRINTDIFF(CI,DAOUEG_I,DAOUEG_O)
       !****** CREATE OPPOSITE NAM *****
       IR       = OUT_NAM(CI,DAOUEG_O)
       !****** CREATE OPPOSITE FIC *****
       IF (FLG_FIC) THEN
          IR=OUT_FIC(CI,IN,ICAD,DAOUEG_O)
          IF(FRMFA(IN,FLGF)) THEN
             PRINT *,"retour vrai et FLGF = ",FLGF
          ELSE
             PRINT *,"retour faux et FLGF = ",FLGF
          ENDIF
       END IF
       !****** NEXT INPUT          *****
    END DO FIC
  END FUNCTION CONEO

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

  INTEGER(KIND=JPIM) FUNCTION OUT_FIC(C,IU,INICAD,DIOEG)
    CHARACTER(LEN=LENNF)                                     :: C
    INTEGER(KIND=JPIM)                                       :: IU
    TYPE(VALOUTEGGX),INTENT(IN)                              :: DIOEG
    TYPE(FACAD)                                              :: INICAD

    TYPE(FACAD)                                    :: NCAD
    INTEGER(KIND=JPIM)                             :: OU, IR, I
    LOGICAL                                        :: FLGF
    CHARACTER(LEN=3_JPIM)                          :: CTY  
    CHARACTER(LEN=LENCH)                           :: NOMCH

    FLGF =.FALSE.
    NCAD = INICAD
    OU = 6_JPIM
    OU = FREE_FILEID(OU+1)
    IF (DIOEG%VAREGG%PARAP%NROTEQ < 0_JPIM) THEN
       CTY="NEW"
    ELSE
       CTY="OLD"
    END IF
    NCAD%VAREGG=DIOEG%VAREGG
    NCAD%CNOMF=TRIM(CTY // '_' // NAME_FILE(C))
    CALL FANMSG(0_JPIM)
    CALL CREATE_FA_CAD(IR, OU, NCAD, FLGF, NCAD%CDIDEN, NCAD%CNOMF) 
    IF (IR == 0_JPIM) THEN    
       CHAMP : DO I=1_JPIM, SIZE(INICAD%CHAMP(:))
          NOMCH=INICAD%CHAMP(I)%NOMCH
          CALL FACOCH(IR,IU,OU,NOMCH(1_JPIM:4_JPIM),0_JPIM,NOMCH(5_JPIM:LENCH))      
       END DO CHAMP
       IF(FRMFA(OU,FLGF)) THEN
          IR=-1
       ELSE
          PRINT *,"retour ok FLGF (init=.F.) = FLGF = ",FLGF
       ENDIF
       CALL FANMSG(1_JPIM)
       IF (IR == 0_JPIM) THEN
          WRITE (*,*) '==> CREATE :' // CTY // '.' // NAME_FILE(C)
       ELSE
          WRITE (*,*) '==> ERROR (',IR,') WHEN CLOSE :' // CTY // '.' // NAME_FILE(C) 
       ENDIF
    ELSE
       WRITE (*,*) '==> ERROR (',IR,') WHEN CREATE CADRE for :' // CTY // '.' // NAME_FILE(C)
    ENDIF
    OUT_FIC = IR
  END FUNCTION OUT_FIC

  INTEGER(KIND=JPIM) FUNCTION PRINTDIFF(C,DGI,DGO)
    CHARACTER(LEN=LENNF)                                     :: C
    TYPE(VALOUTEGGX),INTENT(IN)                              :: DGI, DGO

    INTEGER(KIND=JPIM)                             :: OU, IR, I, J
    TYPE(VALOUTEGGX)                               :: DOEG, DNEG
    INTEGER(KIND=JPIM), DIMENSION(:),ALLOCATABLE   :: PGELON, PGELAT, PGNONX, PGNONY, PGM
    CHARACTER(LEN=LENNF)                           :: A, B, KC, KD

    OU = FREE_FILEID(12_JPIM)
    IF(DGI%VAREGG%PARAP%NROTEQ < 0_JPIM) THEN
       DNEG = DGI
       DOEG = DGO
    ELSE
       DNEG = DGO
       DOEG = DGI
    END IF
    DOEG%VAREGG%PARAG%REF   = ANGLE_DOMAIN(LOLAD(DOEG%VAREGG%PARAG%REF),FPI(),'-+','D')
    DOEG%VAREGG%PARAG%CEN   = ANGLE_DOMAIN(LOLAD(DOEG%VAREGG%PARAG%CEN),FPI(),'-+','D')
    DOEG%VAREGG%PARAG%SW    = ANGLE_DOMAIN(LOLAD(DOEG%VAREGG%PARAG%SW),FPI(),'-+','D')
    DOEG%VAREGG%PARAG%NE    = ANGLE_DOMAIN(LOLAD(DOEG%VAREGG%PARAG%NE),FPI(),'-+','D')
    DOEG%VAREGG%PARAG%ROT   = ANGLE_DOMAIN(LOLAD(DOEG%VAREGG%PARAG%ROT),FPI(),'-+','D')
    DNEG%VAREGG%PARAG%REF   = ANGLE_DOMAIN(LOLAD(DNEG%VAREGG%PARAG%REF),FPI(),'-+','D')
    DNEG%VAREGG%PARAG%CEN   = ANGLE_DOMAIN(LOLAD(DNEG%VAREGG%PARAG%CEN),FPI(),'-+','D')
    DNEG%VAREGG%PARAG%SW    = ANGLE_DOMAIN(LOLAD(DNEG%VAREGG%PARAG%SW),FPI(),'-+','D')
    DNEG%VAREGG%PARAG%NE    = ANGLE_DOMAIN(LOLAD(DNEG%VAREGG%PARAG%NE),FPI(),'-+','D')
    DNEG%VAREGG%PARAG%ROT   = ANGLE_DOMAIN(LOLAD(DNEG%VAREGG%PARAG%ROT),FPI(),'-+','D')
    DNEG%VAREGG%PARAP%EBETA = ANGLE_DOMAIN(DNEG%VAREGG%PARAP%EBETA,FPI(),'-+','D')
    DOEG%VAREGG%PARAP%EBETA = ANGLE_DOMAIN(DOEG%VAREGG%PARAP%EBETA,FPI(),'-+','D')
    OPEN(OU,FILE='DIFF.'// NAME_FILE(C),FORM=CFORM,IOSTAT=IR)
    IF (IR == 0_JPIM) THEN
       WRITE(OU,*)
       WRITE(OU,*) "====================== RESULTS FOR ",TRIM(NAME_FILE(C))," =============================="
       WRITE(OU,*)
       KC = '(A12,3(1X,"|",1X,G16.10))'
       KD = '(A12,3(1X,"|",1X,I16))'
       WRITE(OU,'(A12,3(1X,"|",1X,A16))') "  PARAMETER ","NEW EGGX    ","OLD EGGX     ","DIFF N-O   "
       WRITE(OU,*) "-----------------------------------------------------------------------"
       WRITE(OU,KD) "NROTEQ",DNEG%VAREGG%PARAP%NROTEQ,DOEG%VAREGG%PARAP%NROTEQ, &
            DNEG%VAREGG%PARAP%NROTEQ-DOEG%VAREGG%PARAP%NROTEQ
       WRITE(OU,KC) "ROT%LON",DNEG%VAREGG%PARAG%ROT%LON,DOEG%VAREGG%PARAG%ROT%LON, &
            DNEG%VAREGG%PARAG%ROT%LON-DOEG%VAREGG%PARAG%ROT%LON
       WRITE(OU,KC) "ROT%LAT",DNEG%VAREGG%PARAG%ROT%LAT,DOEG%VAREGG%PARAG%ROT%LAT, &
            DNEG%VAREGG%PARAG%ROT%LAT-DOEG%VAREGG%PARAG%ROT%LAT
       WRITE(OU,KC) "EBETA",DNEG%VAREGG%PARAP%EBETA,DOEG%VAREGG%PARAP%EBETA, &
            DNEG%VAREGG%PARAP%EBETA-DOEG%VAREGG%PARAP%EBETA
       WRITE(OU,KC) "SW%LON",DNEG%VAREGG%PARAG%SW%LON,DOEG%VAREGG%PARAG%SW%LON, &
            DNEG%VAREGG%PARAG%SW%LON-DOEG%VAREGG%PARAG%SW%LON
       WRITE(OU,KC) "SW%LAT",DNEG%VAREGG%PARAG%SW%LAT,DOEG%VAREGG%PARAG%SW%LAT, &
            DNEG%VAREGG%PARAG%SW%LAT-DOEG%VAREGG%PARAG%SW%LAT
       WRITE(OU,KC) "NE%LON",DNEG%VAREGG%PARAG%NE%LON,DOEG%VAREGG%PARAG%NE%LON, &
            DNEG%VAREGG%PARAG%NE%LON-DOEG%VAREGG%PARAG%NE%LON
       WRITE(OU,KC) "NE%LAT",DNEG%VAREGG%PARAG%NE%LAT,DOEG%VAREGG%PARAG%NE%LAT, &
            DNEG%VAREGG%PARAG%NE%LAT-DOEG%VAREGG%PARAG%NE%LAT
       WRITE(OU,KC) "REF%LON",DNEG%VAREGG%PARAG%REF%LON,DOEG%VAREGG%PARAG%REF%LON, &
            DNEG%VAREGG%PARAG%REF%LON-DOEG%VAREGG%PARAG%REF%LON
       WRITE(OU,KC) "REF%LAT",DNEG%VAREGG%PARAG%REF%LAT,DOEG%VAREGG%PARAG%REF%LAT, &
            DNEG%VAREGG%PARAG%REF%LAT-DOEG%VAREGG%PARAG%REF%LAT
       WRITE(OU,KC) "CENTER%LON",DNEG%VAREGG%PARAG%CEN%LON,DOEG%VAREGG%PARAG%CEN%LON, &
            DNEG%VAREGG%PARAG%CEN%LON-DOEG%VAREGG%PARAG%CEN%LON
       WRITE(OU,KC) "CENTER%LAT",DNEG%VAREGG%PARAG%CEN%LAT,DOEG%VAREGG%PARAG%CEN%LAT, &
            DNEG%VAREGG%PARAG%CEN%LAT-DOEG%VAREGG%PARAG%CEN%LAT
       WRITE(OU,KC) "ERPK",DNEG%VAREGG%PARAP%ERPK,DOEG%VAREGG%PARAP%ERPK, &
            DNEG%VAREGG%PARAP%ERPK-DOEG%VAREGG%PARAP%ERPK
       WRITE(OU,KD) "KSOTRP",DNEG%VAREGG%PARAP%NSOTRP,DOEG%VAREGG%PARAP%NSOTRP, &
            DNEG%VAREGG%PARAP%NSOTRP-DOEG%VAREGG%PARAP%NSOTRP
       WRITE(OU,KD) "KGIVO",DNEG%VAREGG%PARAP%NGIVO,DOEG%VAREGG%PARAP%NGIVO, &
            DNEG%VAREGG%PARAP%NGIVO-DOEG%VAREGG%PARAP%NGIVO 
       WRITE(OU,KD) "NDLON",DNEG%VAREGG%INDICES%NDLON,DOEG%VAREGG%INDICES%NDLON, &
            DNEG%VAREGG%INDICES%NDLON-DOEG%VAREGG%INDICES%NDLON
       WRITE(OU,KD) "NDGL",DNEG%VAREGG%INDICES%NDGL,DOEG%VAREGG%INDICES%NDGL, &
            DNEG%VAREGG%INDICES%NDGL-DOEG%VAREGG%INDICES%NDGL
       WRITE(OU,KD) "KDLUN",DNEG%VAREGG%INDICES%NDLUN,DOEG%VAREGG%INDICES%NDLUN, &
            DNEG%VAREGG%INDICES%NDLUN-DOEG%VAREGG%INDICES%NDLUN
       WRITE(OU,KD) "KDLUX",DNEG%VAREGG%INDICES%NDLUX,DOEG%VAREGG%INDICES%NDLUX, &
            DNEG%VAREGG%INDICES%NDLUX-DOEG%VAREGG%INDICES%NDLUX
       WRITE(OU,KD) "KDGUN",DNEG%VAREGG%INDICES%NDGUN,DOEG%VAREGG%INDICES%NDGUN, &
            DNEG%VAREGG%INDICES%NDGUN-DOEG%VAREGG%INDICES%NDGUN
       WRITE(OU,KD) "KDGUX",DNEG%VAREGG%INDICES%NDGUX,DOEG%VAREGG%INDICES%NDGUX, &
            DNEG%VAREGG%INDICES%NDGUX-DOEG%VAREGG%INDICES%NDGUX
       WRITE(OU,KC) "PDL%ONX",DNEG%VAREGG%PARAG%EDEL%ONX,DOEG%VAREGG%PARAG%EDEL%ONX, &
            DNEG%VAREGG%PARAG%EDEL%ONX-DOEG%VAREGG%PARAG%EDEL%ONX
       WRITE(OU,KC) "PDL%ONY",DNEG%VAREGG%PARAG%EDEL%ONY,DOEG%VAREGG%PARAG%EDEL%ONY, &
            DNEG%VAREGG%PARAG%EDEL%ONY-DOEG%VAREGG%PARAG%EDEL%ONY
       WRITE(OU,*)
       ALLOCATE(PGELON(1:2))
       ALLOCATE(PGELAT(1:2))
       ALLOCATE(PGNONX(1:2))
       ALLOCATE(PGNONY(1:2))
       ALLOCATE(PGM(1:2))
       PGELON=MAXLOC(ABS(DNEG%PGE(:,:)%LON-DOEG%PGE(:,:)%LON))
       PGELAT=MAXLOC(ABS(DNEG%PGE(:,:)%LAT-DOEG%PGE(:,:)%LAT))
       PGNONX=MAXLOC(ABS(DNEG%PGN(:,:)%LON-DOEG%PGN(:,:)%LON))
       PGNONY=MAXLOC(ABS(DNEG%PGN(:,:)%LAT-DOEG%PGN(:,:)%LAT))
       PGM   =MAXLOC(ABS(DNEG%PGM(:,:)-DOEG%PGM(:,:)))
       A="(A37,G16.10,2(A15,I4))"
       WRITE(OU,*) "------------------------------------------------------------------------------------------"
       WRITE(OU,A) "   MAX OF ABS DIFF OF PGE(:,:)%LON : ",MAXVAL(ABS(DNEG%PGE(:,:)%LON-DOEG%PGE(:,:)%LON)),&
            &"    INDICES I :",PGELON(1)+DNEG%VAREGG%INDICES%NDLUN-1,"    INDICES J :",PGELON(2)+DNEG%VAREGG%INDICES%NDGUN-1
       WRITE(OU,A) "   MAX OF ABS DIFF OF PGE(:,:)%LAT : ",MAXVAL(ABS(DNEG%PGE(:,:)%LAT-DOEG%PGE(:,:)%LAT)),&
            &"    INDICES I :",PGELAT(1)+DNEG%VAREGG%INDICES%NDLUN-1,"    INDICES J :",PGELAT(2)+DNEG%VAREGG%INDICES%NDGUN-1
       WRITE(OU,*) "------------------------------------------------------------------------------------------"
       WRITE(OU,A) "   MAX OF ABS DIFF OF PGN(:,:)%LON : ",MAXVAL(ABS(DNEG%PGN(:,:)%LON-DOEG%PGN(:,:)%LON)),&
            &"    INDICES I :",PGNONX(1)+DNEG%VAREGG%INDICES%NDLUN-1,"    INDICES J :",PGNONX(2)+DNEG%VAREGG%INDICES%NDGUN-1
       WRITE(OU,A) "   MAX OF ABS DIFF OF PGN(:,:)%LAT : ",MAXVAL(ABS(DNEG%PGN(:,:)%LAT-DOEG%PGN(:,:)%LAT)),&
            &"    INDICES I :",PGNONY(1)+DNEG%VAREGG%INDICES%NDLUN-1,"    INDICES J :",PGNONY(2)+DNEG%VAREGG%INDICES%NDGUN-1
       WRITE(OU,*) "------------------------------------------------------------------------------------------"
       WRITE(OU,A) "   MAX OF ABS DIFF OF PGM(:,:)     : ",MAXVAL(ABS(DNEG%PGM(:,:)-DOEG%PGM(:,:))),&
            &"    INDICES I :",PGM(1)+DNEG%VAREGG%INDICES%NDLUN-1,"    INDICES J :",PGM(2)+DNEG%VAREGG%INDICES%NDGUN-1
       WRITE(OU,*) "-----------------------------------------------------------------------------------------------------------"
       B="(2(A11,I4,A1,I4,A8,G16.10),A16,G16.10)"
       I=PGELON(1)+DNEG%VAREGG%INDICES%NDLUN-1
       J=PGELON(2)+DNEG%VAREGG%INDICES%NDGUN-1
       WRITE(OU,B) "   NEW%PGE(",I,",",J,")%LON : ",DNEG%PGE(I,J)%LON,"   OLD%PGE(",I,",",J,")%LON : ",DOEG%PGE(I,J)%LON,&
            &"       ABSDIFF : ",ABS(DNEG%PGE(I,J)%LON-DOEG%PGE(I,J)%LON)
       I=PGELAT(1)+DNEG%VAREGG%INDICES%NDLUN-1
       J=PGELAT(2)+DNEG%VAREGG%INDICES%NDGUN-1
       WRITE(OU,B) "   NEW%PGE(",I,",",J,")%LAT : ",DNEG%PGE(I,J)%LAT,"   OLD%PGE(",I,",",J,")%LAT : ",DOEG%PGE(I,J)%LAT,&
            &"       ABSDIFF : ",ABS(DNEG%PGE(I,J)%LAT-DOEG%PGE(I,J)%LAT)
       I=PGNONX(1)+DNEG%VAREGG%INDICES%NDLUN-1
       J=PGNONX(2)+DNEG%VAREGG%INDICES%NDGUN-1
       WRITE(OU,B) "   NEW%PGN(",I,",",J,")%LON : ",DNEG%PGN(I,J)%LON,"   OLD%PGN(",I,",",J,")%LON : ",DOEG%PGN(I,J)%LON,&
            &"       ABSDIFF : ",ABS(DNEG%PGN(I,J)%LON-DOEG%PGN(I,J)%LON)
       I=PGNONY(1)+DNEG%VAREGG%INDICES%NDLUN-1
       J=PGNONY(2)+DNEG%VAREGG%INDICES%NDGUN-1
       WRITE(OU,B) "   NEW%PGN(",I,",",J,")%LAT : ",DNEG%PGN(I,J)%LAT,"   OLD%PGN(",I,",",J,")%LAT : ",DOEG%PGN(I,J)%LAT,&
            &"       ABSDIFF : ",ABS(DNEG%PGN(I,J)%LAT-DOEG%PGN(I,J)%LAT)
       I=PGM(1)+DNEG%VAREGG%INDICES%NDLUN-1
       J=PGM(2)+DNEG%VAREGG%INDICES%NDGUN-1
       WRITE(OU,B) "   NEW%PGM(",I,",",J,")     : ",DNEG%PGM(I,J)    ,"   OLD%PGM(",I,",",J,")     : ",DOEG%PGM(I,J)    ,&
            &"       ABSDIFF : ",ABS(DNEG%PGM(I,J)-DOEG%PGM(I,J))
       WRITE(OU,*) "-----------------------------------------------------------------------------------------------------------"
       CLOSE(OU,IOSTAT=IR)
       IF (IR == 0_JPIM) THEN
          WRITE (*,*) '==> CREATE :' //'DIFF.'// NAME_FILE(C)
       ELSE
          WRITE (*,*) '==> ERROR (',IR,') WHEN CLOSE :' //'DIFF.' // NAME_FILE(C) 
       ENDIF
    ELSE
       WRITE (*,*) '==> ERROR (',IR,') WHEN CREATE :' //'DIFF.'// NAME_FILE(C)
    ENDIF
    PRINTDIFF = IR   
  END FUNCTION PRINTDIFF
END MODULE CONEO_MOD

