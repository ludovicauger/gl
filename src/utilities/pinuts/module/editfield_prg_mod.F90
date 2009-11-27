MODULE EDITFIELD_MOD
  !
  ! Version 2008.1127 by JD GRIL
  !
#include "mykind.h"
  !
  USE PARKIND1, ONLY : JPIM, JPRB
  USE EGGANGLES, ONLY : ANGLE_DOMAIN, LOLA
  USE CONSTANTES_STANDART, ONLY : LENCH, LENNF, RTD, FPI, CDEGR, CFORM, CUNKW
  USE DATAS_FA, ONLY : ALIFA, FACAD
  USE NEW_TYPES, ONLY : VALOUTEGGX, XY_COORD, FACAD
  USE CADRE_FA, ONLY : DATA_FA_CAD, PRINT_DATA_FA
  USE ARRAY_LIB, ONLY : REDIM
  USE EGGX_TOOLS, ONLY : OUTEGGX, NEAREST_POINTS
  USE EGGPACK, ONLY : XY, XY_TO_LATLON, XY_NEW_TO_STD_ORIGIN, REF_DATAS
  USE STRING_CONVERT, ONLY : NAME_FILE, ASSIGNMENT(=)
  USE NAMLIST, ONLY : FIELD_SELECTOR
  USE DEBUG_MOD, ONLY : FREE_FILEID

  IMPLICIT NONE

CONTAINS

  INTEGER(KIND=JPIM) FUNCTION EDITFIELD (NARG) RESULT (IRROR)

    INTEGER(KIND=JPIM), INTENT(IN)                                          :: NARG

    TYPE(FACAD)                                                  :: ICAD
    TYPE(VALOUTEGGX)                                             :: OUTEGG
    TYPE(LOLA)                                                   :: CSW, CNE, NCSW, NCNE
    TYPE(XY_COORD)                                               :: PSW, PNE
    TYPE(XY)                                                     :: CXY, PXY
    INTEGER(KIND=JPIM)                                           :: IR, IU, OU, IN, J, I, NBCHP, WIDF
    INTEGER(KIND=JPIM), DIMENSION(1_JPIM)                        :: RLOC       
    INTEGER(KIND=JPIM), DIMENSION(1_JPIM:50_JPIM,1_JPIM:50_JPIM) :: L=-1_JPIM 
    INTEGER(KIND=JPIM)                                           :: ITMPLUN, ITMPGUN, ITMPLUX, ITMPGUX, ITMPLON, ITMPDGL, &
                                                                    IXTRAZG, IXTRAZD, IXTRAZ, IXTRAMB, IXTRAMH, IXTRAM, IG, IB
    REAL(KIND=JPRB), DIMENSION(:), ALLOCATABLE                   :: LON, LAT
    REAL(KIND=JPRB), DIMENSION(:,:), ALLOCATABLE                 :: NEWCH, TMPCH, MX, MN
    CHARACTER(LEN=LENNF)                                         :: CI, CN, CO, CNBCHP, A, B, C, D, E, E1, F, G, H, A1
    CHARACTER(LEN=1_JPIM)                                        :: VIEW='E'
    CHARACTER(LEN=LENCH), DIMENSION(1_JPIM:50_JPIM)              :: TABCH=''
    CHARACTER(LEN=LENCH), DIMENSION(:), POINTER                  :: TABCHFI
    CHARACTER(LEN=LENCH), DIMENSION(:), ALLOCATABLE              :: TABCHF
    LOGICAL                                                      :: FLGF, INFO, LDAT, LPG 
    !
    ! A cause du compilateur hp jusqu a la version 2.5.3
    ! ou il faut utiliser le getarg de la lib77 (avec +U77)
    !
    _EXTERN1_(IARGC, GETARG)
    !
    NAMELIST /NAML/ INFO, LDAT, VIEW, CSW, CNE, PSW, PNE, TABCH, L, LPG
    ! init
    IRROR= 0_JPIM
    IU      = FREE_FILEID(11_JPIM)
    OU      = FREE_FILEID(IU+1_JPIM)
    IN      = FREE_FILEID(OU+1_JPIM)
    FLGF    = .FALSE.
    INFO    = .FALSE.
    LPG     = .FALSE.
    LDAT    = .TRUE.
    CSW%LON = -999._JPRB
    CSW%LAT = -999._JPRB
    CNE%LON = -999._JPRB
    CNE%LAT = -999._JPRB
    PSW%X   = 0_JPIM
    PSW%Y   = 0_JPIM
    PNE%X   = 9999999_JPIM
    PNE%Y   = 9999999_JPIM
    ! debut
    SELECT CASE(NARG)
    CASE(2_JPIM:)
       CALL GETARG(1_JPIM,CN)
       OPEN(IN,FILE=CN,STATUS='OLD')
       PRINT *,'NAMELIST FILE ',TRIM(CN),' OPENED'
       READ(IN,NAML)
       CLOSE(IN)
       !
       DO J=2_JPIM,NARG
          CALL GETARG(J,CI)
          CALL DATA_FA_CAD(IR, IU, CI, ICAD, FLGF)
          CALL PRINT_DATA_FA(ICAD,CDEGR,'INFO.' // NAME_FILE(CI))
          CO = 'ASCII.' // TRIM(NAME_FILE(CI)) 
          ! In/Outputs are in 0+R       
          IF (ICAD%VAREGG%PARAP%ZCODIL >= 0.0) THEN
             !LMAP=.TRUE. : non academique - voir suegeo1
             ! Creation d'un "surdomaine"  (1,NDLON+ZE;1,NDGL+ZE) de meme proj/grille et de meme centre
             ITMPLUN = ICAD%VAREGG%INDICES%NDLUN
             ITMPGUN = ICAD%VAREGG%INDICES%NDGUN
             ITMPLUX = ICAD%VAREGG%INDICES%NDLUX
             ITMPGUX = ICAD%VAREGG%INDICES%NDGUX
             ITMPLON = ICAD%VAREGG%INDICES%NDLON
             ITMPDGL = ICAD%VAREGG%INDICES%NDGL
             !
             IXTRAZG = ITMPLUN-1_JPIM
             IXTRAZD = ITMPLON-ITMPLUX
             IXTRAZ  = max(IXTRAZG,IXTRAZD)
             IXTRAMB = ITMPGUN-1_JPIM
             IXTRAMH = ITMPDGL-ITMPGUX
             IXTRAM  = max(IXTRAMB,IXTRAMH)
             ! creation d'un nouveau domaine centre sur l'initial 
             ICAD%VAREGG%INDICES%NDLUN = 1_JPIM
             ICAD%VAREGG%INDICES%NDGUN = 1_JPIM
             ICAD%VAREGG%INDICES%NDLUX = ITMPLUX-ITMPLUN+1_JPIM+2_JPIM*IXTRAZ
             ICAD%VAREGG%INDICES%NDGUX = ITMPGUX-ITMPGUN+1_JPIM+2_JPIM*IXTRAM
             ICAD%VAREGG%INDICES%NDLON = ICAD%VAREGG%INDICES%NDLUX
             ICAD%VAREGG%INDICES%NDGL  = ICAD%VAREGG%INDICES%NDGUX
          ENDIF
          OUTEGG = OUTEGGX(ICAD)
          IF (ICAD%VAREGG%PARAP%ZCODIL >= 0.0) THEN
             !LMAP=.TRUE. : non academique - voir suegeo1
             ! extraction des donnees de (ZE,NDLON+ZE;ZE,NDGL+ZE) dans (1,NDLON;1,NDGL)
             IG = IXTRAZ-IXTRAZG+1_JPIM
             IB = IXTRAM-IXTRAMB+1_JPIM
             ! rearrangement des tableaux a partir de ZE+1,ZE+1
             OUTEGG%PGE(1:ITMPLON,1:ITMPDGL)%LON = OUTEGG%PGE(IG:IG+ITMPLON-1_JPIM,IB:IB+ITMPDGL-1_JPIM)%LON
             OUTEGG%PGE(1:ITMPLON,1:ITMPDGL)%LAT = OUTEGG%PGE(IG:IG+ITMPLON-1_JPIM,IB:IB+ITMPDGL-1_JPIM)%LAT
             OUTEGG%PGM(1:ITMPLON,1:ITMPDGL)     = OUTEGG%PGM(IG:IG+ITMPLON-1_JPIM,IB:IB+ITMPDGL-1_JPIM)
             OUTEGG%PGN(1:ITMPLON,1:ITMPDGL)%LON = OUTEGG%PGN(IG:IG+ITMPLON-1_JPIM,IB:IB+ITMPDGL-1_JPIM)%LON
             OUTEGG%PGN(1:ITMPLON,1:ITMPDGL)%LAT = OUTEGG%PGN(IG:IG+ITMPLON-1_JPIM,IB:IB+ITMPDGL-1_JPIM)%LAT
             ! recup des valeurs initiales
             ICAD%VAREGG%INDICES%NDLUN = ITMPLUN
             ICAD%VAREGG%INDICES%NDGUN = ITMPGUN   
             ICAD%VAREGG%INDICES%NDLUX = ITMPLUX
             ICAD%VAREGG%INDICES%NDGUX = ITMPGUX
             ICAD%VAREGG%INDICES%NDLON = ITMPLON
             ICAD%VAREGG%INDICES%NDGL  = ITMPDGL
          ENDIF
          SELECT CASE (VIEW)
          CASE ('C')
             PSW%X = ICAD%VAREGG%INDICES%NDLUN+ICAD%VAREGG%INDICES%NBZONL
             PSW%Y = ICAD%VAREGG%INDICES%NDGUN+ICAD%VAREGG%INDICES%NBZONG
             PNE%X = ICAD%VAREGG%INDICES%NDLUX-ICAD%VAREGG%INDICES%NBZONL
             PNE%Y = ICAD%VAREGG%INDICES%NDGUX-ICAD%VAREGG%INDICES%NBZONG
          CASE ('I')
             PSW%X = ICAD%VAREGG%INDICES%NDLUN
             PSW%Y = ICAD%VAREGG%INDICES%NDGUN
             PNE%X = ICAD%VAREGG%INDICES%NDLUX
             PNE%Y = ICAD%VAREGG%INDICES%NDGUX
          CASE ('E')
             PSW%X = 1_JPIM
             PSW%Y = 1_JPIM
             PNE%X = ICAD%VAREGG%INDICES%NDLON
             PNE%Y = ICAD%VAREGG%INDICES%NDGL
          CASE ('Z')
             IF (ICAD%VAREGG%PARAP%ZCODIL >= 0.0) THEN
                !LMAP=.TRUE. : non academique - voir suegeo1
                CALL NEAREST_POINTS(IR, ICAD%VAREGG, OUTEGG, CSW, NCSW, PSW)
                CALL NEAREST_POINTS(IR, ICAD%VAREGG, OUTEGG, CNE, NCNE, PNE)
             ELSE
                !LMAP=.FALSE. : academique - voir suegeo1
                WRITE (*,*)
                WRITE (*,*) '************************** INFO ********************************'
                WRITE (*,*) "ACADEMIC CASE : ONLY INDEX (C, I, E, P)"
                WRITE (*,*) "I SELECT FOR YOU FULL DOMAIN"
                PSW%X = 1_JPIM
                PSW%Y = 1_JPIM
                PNE%X = ICAD%VAREGG%INDICES%NDLON
                PNE%Y = ICAD%VAREGG%INDICES%NDGL             
             ENDIF
          CASE ('P')
             PNE%X = MIN(ICAD%VAREGG%INDICES%NDLON,MAX(PNE%X,1_JPIM)) ! anti debordement [1,NDLON]           
             PSW%X = MIN(MAX(1_JPIM,PSW%X),PNE%X) ! anti debordement [1,PNE%X]
             PNE%Y = MIN(ICAD%VAREGG%INDICES%NDGL,MAX(PNE%Y,1_JPIM))! anti debordement [1,NDGL]
             PSW%Y = MIN(MAX(1_JPIM,PSW%Y),PNE%Y) ! anti debordement [1,PNE%Y]               
          CASE DEFAULT
             WRITE (*,*)
             WRITE (*,*) '************************** INFO ********************************'
             WRITE (*,*) "VIEW NE PEUT PRENDRE QUE LES VALEURS C,I,E,Z,P"
             IRROR=-3_JPIM
             RETURN             
          END SELECT
          ALLOCATE(LON(1_JPIM:(PNE%X-PSW%X+1_JPIM)*(PNE%Y-PSW%Y+1_JPIM)))
          ALLOCATE(LAT(1_JPIM:(PNE%X-PSW%X+1_JPIM)*(PNE%Y-PSW%Y+1_JPIM)))
          LON(:) = REDIM(OUTEGG%PGE(PSW%X:PNE%X,PSW%Y:PNE%Y)%LON )
          LAT(:) = REDIM(OUTEGG%PGE(PSW%X:PNE%X,PSW%Y:PNE%Y)%LAT )
          IF (ICAD%VAREGG%PARAP%ZCODIL >= 0.0) THEN
             !LMAP=.TRUE. : non academique - voir suegeo1                  
             LON    = ANGLE_DOMAIN(LON,FPI(),"-+","R")
             LON    = LON*RTD
             LAT    = LAT*RTD
          END IF
          IF (LPG) THEN
             NBCHP = 3_JPIM
          ELSE
             NBCHP = 0_JPIM
          END IF
          CALL FIELD_SELECTOR(ICAD%CHAMP(:)%NOMCH,TABCH,L,TABCHFI)
          IF (ASSOCIATED(TABCHFI)) THEN
             NBCHP = SIZE(TABCHFI) + NBCHP
             ALLOCATE(TABCHF(1_JPIM:NBCHP))
             ALLOCATE(NEWCH(1_JPIM:NBCHP,1_JPIM:(PNE%X-PSW%X+1_JPIM)*(PNE%Y-PSW%Y+1_JPIM)))
             ALLOCATE(MX(1_JPIM:5_JPIM,1_JPIM:NBCHP))
             ALLOCATE(MN(1_JPIM:5_JPIM,1_JPIM:NBCHP))        
             MX    = 0.0_JPRB
             MN    = 0.0_JPRB
             NEWCH = 0.0_JPRB
             IF (LPG) THEN
                TABCHF(1_JPIM)       = "MAP FACTOR"
                TABCHF(2_JPIM)       = "COMPAS X"
                TABCHF(3_JPIM)       = "COMPAS Y"    
                TABCHF(4_JPIM:NBCHP) = TABCHFI(1_JPIM:)
             ELSE
                TABCHF               = TABCHFI 
             ENDIF
             CHAMP : DO I=1_JPIM, NBCHP
                ALLOCATE(TMPCH(1_JPIM:ICAD%VAREGG%INDICES%NDLON,1_JPIM:ICAD%VAREGG%INDICES%NDGL)) 
                IF (LPG) THEN
                   SELECT CASE (I)
                   CASE(1_JPIM)
                      TMPCH(1_JPIM:,1_JPIM:) = OUTEGG%PGM(PSW%X:PNE%X,PSW%Y:PNE%Y)
                   CASE(2_JPIM)
                      TMPCH(1_JPIM:,1_JPIM:) = OUTEGG%PGN(PSW%X:PNE%X,PSW%Y:PNE%Y)%LON
                   CASE(3_JPIM)
                      TMPCH(1_JPIM:,1_JPIM:) = OUTEGG%PGN(PSW%X:PNE%X,PSW%Y:PNE%Y)%LAT
                   CASE DEFAULT
                      TMPCH(1_JPIM:,1_JPIM:) = ALIFA(IU,ICAD,TABCHF(I))
                   END SELECT
                ELSE       
                   TMPCH(1_JPIM:,1_JPIM:) = ALIFA(IU,ICAD,TABCHF(I))
                ENDIF
                NEWCH(I,1_JPIM:) = REDIM(TMPCH(PSW%X:PNE%X,PSW%Y:PNE%Y))
                MX(1_JPIM,I) = MAXVAL(NEWCH(I,:))
                MN(1_JPIM,I) = MINVAL(NEWCH(I,:))
                MX(2_JPIM:3_JPIM,I) = MAXLOC(TMPCH(PSW%X:PNE%X,PSW%Y:PNE%Y))
                MX(2_JPIM,I) = MX(2_JPIM,I)+PSW%X-1_JPIM
                MX(3_JPIM,I) = MX(3_JPIM,I)+PSW%Y-1_JPIM
                RLOC = MAXLOC(NEWCH(I,:))
                MX(4_JPIM,I) = LON(RLOC(1_JPIM))
                MX(5_JPIM,I) = LAT(RLOC(1_JPIM))
                MN(2_JPIM:3_JPIM,I) = MINLOC(TMPCH(PSW%X:PNE%X,PSW%Y:PNE%Y))
                MN(2_JPIM,I) = MN(2_JPIM,I)+PSW%X-1_JPIM
                MN(3_JPIM,I) = MN(3_JPIM,I)+PSW%Y-1_JPIM
                RLOC = MINLOC(NEWCH(I,:))
                MN(4_JPIM,I) = LON(RLOC(1_JPIM))
                MN(5_JPIM,I) = LAT(RLOC(1_JPIM))
                DEALLOCATE(TMPCH)
             END DO CHAMP
             CNBCHP = NBCHP
             A    = '(2(1X,F9.4),' // TRIM(CNBCHP) // '(1X,G16.10))'
             A1   = '(A29,' // TRIM(CNBCHP) // '(2X,A16))' 
             B    = '(2(1X,A9),' // TRIM(CNBCHP) // '(1X,A16))'
             WIDF = MAX(29_JPIM+NBCHP*18_JPIM,65_JPIM)
             OPEN(OU,FILE=CO,FORM=CFORM,RECL=WIDF)
             IF ((INFO).OR.(.NOT.LDAT)) THEN
                C = '(1X,A17,1X,I4)'
                D = '(5X,2(1X,A7),2(1X,A3),' // TRIM(CNBCHP) // '(2X,A16))'
                E = '(A5,2(1X,F7.2),2(1X,I3),' // TRIM(CNBCHP) // '(2X,G16.10))'
                E1= '(A5,16X,2(1X,I3),' // TRIM(CNBCHP) // '(2X,G16.10))'                
                F = '(A29,' // TRIM(CNBCHP) // '(2X,G16.10))'
                G = '(A29,' // TRIM(CNBCHP) // '(2(2X,F7.2)))'
                H = '(A29,' // TRIM(CNBCHP) // '(2(6X,I3)))'
                WRITE (OU,*) '***************************** INFO *****************************'
                WRITE (OU,*) ' (NOTE THAT X AND Y COORDINATES ARE RELATIVES AT TOTAL DOMAIN, '
                WRITE (OU,*) '  FROM 1 TO NDLON, AND FROM 1 TO NDGL. TO HAVE THE REAL INDEX  '
                WRITE (OU,*) '        IN THE DATA ARRAY USE : INDEX = (Y-1)*NDLON+X .)'
                WRITE (OU,*)
                WRITE (OU,C) 'ARRAY SIZE ON X :',(PNE%X-PSW%X+1_JPIM)
                WRITE (OU,C) 'ARRAY SIZE ON Y :',(PNE%Y-PSW%Y+1_JPIM)
                IF (ICAD%VAREGG%PARAP%ZCODIL >= 0.0) THEN
                   !LMAP=.TRUE. : non academique - voir suegeo1
                   WRITE (OU,D) '  LON  ','  LAT  ',' X ',' Y ',TABCHF(1_JPIM:NBCHP)
                   WRITE (OU,E) ' SW :',LON(1_JPIM),LAT(1_JPIM),PSW%X,PSW%Y,NEWCH(1_JPIM:NBCHP,1_JPIM)
                   WRITE (OU,E) ' NE :',LON((PNE%X-PSW%X+1_JPIM)*(PNE%Y-PSW%Y+1_JPIM)), &
                        LAT((PNE%X-PSW%X+1_JPIM)*(PNE%Y-PSW%Y+1_JPIM)), &
                        PNE%X,PNE%Y,NEWCH(1_JPIM:NBCHP,(PNE%X-PSW%X+1_JPIM)*(PNE%Y-PSW%Y+1_JPIM))
                   WRITE (OU,F) ' MAXIMUM VALUES ON ARRAY    :',MX(1_JPIM,1_JPIM:NBCHP)
                   WRITE (OU,G) ' AT LON-LAT COORDINATES PT  :',MX(4_JPIM:5_JPIM,1_JPIM:NBCHP)
                   WRITE (OU,H) ' AT X AND Y COORDINATES PT  :',INT(MX(2_JPIM:3_JPIM,1_JPIM:NBCHP))
                   WRITE (OU,F) ' MINIMUM VALUES ON ARRAY    :',MN(1_JPIM,1_JPIM:NBCHP)
                   WRITE (OU,G) ' AT LON-LAT COORDINATES PT  :',MN(4_JPIM:5_JPIM,1_JPIM:NBCHP)
                   WRITE (OU,H) ' AT X AND Y COORDINATES PT  :',INT(MN(2_JPIM:3_JPIM,1_JPIM:NBCHP))
                   WRITE (OU,*) '****************************************************************'
                   IF (LDAT) THEN   
                      WRITE (OU,B) '   LON   ','   LAT   ',TABCHF(1_JPIM:NBCHP)
                   ENDIF
                ELSE
                   !LMAP=.FALSE. : academique - voir suegeo1
                   WRITE (OU,*) '+++++++++++++++++++++++++++++++++++++++++++++'
                   WRITE (OU,*) '+=======> TAKE CARE : ACADEMIC CASE <=======+'
                   WRITE (OU,*) '+++++++++++++++++++++++++++++++++++++++++++++'
                   WRITE (OU,D) '       ','       ',' X ',' Y ',TABCHF(1_JPIM:NBCHP)
                   WRITE (OU,E1) ' SW :',PSW%X,PSW%Y,NEWCH(1_JPIM:NBCHP,1_JPIM)
                   WRITE (OU,E1) ' NE :',PNE%X,PNE%Y,NEWCH(1_JPIM:NBCHP,(PNE%X-PSW%X+1_JPIM)*(PNE%Y-PSW%Y+1_JPIM))
                   WRITE (OU,F) ' MAXIMUM VALUES ON ARRAY    :',MX(1_JPIM,1_JPIM:NBCHP)
                   WRITE (OU,H) ' AT X AND Y COORDINATES PT  :',INT(MX(2_JPIM:3_JPIM,1_JPIM:NBCHP))
                   WRITE (OU,F) ' MINIMUM VALUES ON ARRAY    :',MN(1_JPIM,1_JPIM:NBCHP)
                   WRITE (OU,H) ' AT X AND Y COORDINATES PT  :',INT(MN(2_JPIM:3_JPIM,1_JPIM:NBCHP))
                   WRITE (OU,*) '****************************************************************'
                   IF (LDAT) THEN   
                      WRITE (OU,B) '    X    ','    Y    ',TABCHF(1_JPIM:NBCHP)
                   ENDIF
                ENDIF
                WRITE (OU,*)
             END IF
             WRITE (*,*)
             WRITE (*,*)  '************************** INFO ********************************'
             WRITE (*,A1) 'ORDRE des CHAMPS VALABLES  : ',TABCHF(1_JPIM:NBCHP)          
             IF (LDAT) THEN
                DO I=1_JPIM,(PNE%X-PSW%X+1_JPIM)*(PNE%Y-PSW%Y+1_JPIM)
                   WRITE (OU,A) LON(I), LAT(I), NEWCH(1_JPIM:NBCHP,I)
                END DO
             ENDIF
             DEALLOCATE(LON)
             DEALLOCATE(LAT)
             DEALLOCATE(NEWCH)
             DEALLOCATE(TABCHF)
             DEALLOCATE(MX)
             DEALLOCATE(MN)
          ELSE
             WRITE (*,*)
             WRITE (*,*)  '************************** INFO ********************************'
             WRITE (*,*) "PAS de CHAMP VALABLE pour le FICHIER : " // CI
          END IF
          CALL FAIRME(IR,IU,CUNKW)
          CLOSE(OU)
       END DO
    CASE DEFAULT
       WRITE (*,*)
       WRITE (*,*) '************************** INFO ********************************'
       WRITE (*,*) "IL FAUT AU MOINS 2 ARGUMENTS."
       IRROR=-1_JPIM
       RETURN          
    END SELECT
  END FUNCTION EDITFIELD
END MODULE EDITFIELD_MOD
