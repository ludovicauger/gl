MODULE ECTOPLASM_MOD
  !
  ! Version 2005.1118 by JD GRIL
  !
#include "mykind.h"
  !
  USE PARKIND1, ONLY : JPIM, JPRB
  USE CONSTANTES_STANDART, ONLY : LENNF, LENCH, CDEGR, CUNKW, CFORM
  USE NEW_TYPES, ONLY : FACAD, WUV, DELTA
  USE STRING_CONVERT, ONLY : NAME_FILE, STR_REPCHAR, ASSIGNMENT(=)
  USE NAMLIST, ONLY : CHK_WIND_FIELD, FIELD_SELECTOR, UV_WIND
  USE CADRE_FA, ONLY : DATA_FA_CAD, PRINT_DATA_FA
  USE DATAS_FA, ONLY : ELIPS_AREA, ELIPS_NRJ, EWN2MN, VORTI, DIVERG
  USE DEBUG_MOD, ONLY : FREE_FILEID
  USE ADD_OP, ONLY : OPERATOR(/=)

  IMPLICIT NONE 

CONTAINS

  INTEGER(KIND=JPIM) FUNCTION ECTO (NARG) RESULT (IRROR)

    INTEGER(KIND=JPIM), INTENT(IN)                                          :: NARG

    TYPE(FACAD)                                                :: ICAD, ICADD
    TYPE(WUV),DIMENSION(:), POINTER                            :: SKE, SVD, TMP
    TYPE(DELTA),DIMENSION(:), POINTER                          :: EWT 
    INTEGER(KIND=JPIM), PARAMETER                              :: MAXC=50_JPIM, MAXL=100_JPIM
    INTEGER(KIND=JPIM)                                         :: IR, IU, IUD, OU, IN, I, S, J, NBCHP, H, MNTC, &
         MXTC, WIDF, K, DIFFMODE, SIZN, SIZKE, SIZVD , &
         MNTRUNC = 0_JPIM, MXTRUNC = MAXL*MAXL
    INTEGER(KIND=JPIM),DIMENSION(1_JPIM:MAXL,1_JPIM:MAXC)      :: L=-1_JPIM, LKE=-1_JPIM, LVD=-1_JPIM
    REAL(KIND=JPRB),DIMENSION(:),ALLOCATABLE                   :: EN,ENU,ENV,EN2
    REAL(KIND=JPRB),DIMENSION(:,:),ALLOCATABLE                 :: R
    CHARACTER(LEN=LENNF)                                       :: CI, CN, CO, CID, A, B, CNBCHP, CA, CB, FNAME       
    CHARACTER(LEN=LENCH), DIMENSION(:), POINTER                :: POSIB, POSIBKE, POSIBVD, TMPOSIB
    CHARACTER(LEN=LENCH), DIMENSION(1_JPIM:MAXC)               :: C='', CKE='', CVD=''
    LOGICAL                                                    :: FLGF, LLN  =.FALSE.,  LROW =.FALSE. 
    !
    ! A cause du compilateur hp jusqu a la version 2.5.3
    ! ou il faut utiliser le getarg de la lib77 (avec +U77)
    !
    _EXTERN1_(IARGC, GETARG)

    NAMELIST /NAMNAM/ C, L, CKE, LKE, CVD, LVD /NAML/ LLN, LROW, MNTRUNC, MXTRUNC

    NULLIFY(SKE)
    NULLIFY(SVD)
    NULLIFY(TMP)
    NULLIFY(POSIB)
    NULLIFY(POSIBKE)
    NULLIFY(POSIBVD)
    IRROR= 0_JPIM
    IU   = FREE_FILEID(11_JPIM)
    OU   = FREE_FILEID(IU+1_JPIM)
    IN   = FREE_FILEID(OU+1_JPIM)
    IUD  = FREE_FILEID(IN+1_JPIM)
    FLGF = .FALSE.

    SELECT CASE(NARG)
    CASE(2_JPIM:)
       CALL GETARG(1_JPIM,CN)
       IF (TRIM(CN) == '-D') THEN
          IF (NARG == 4_JPIM) THEN
             !MODE DIFF
             CALL GETARG(2_JPIM,CN)
             DIFFMODE = 1_JPIM
          ELSE
             PRINT *, "SI OPTION -D (DIFFERENCE) ALORS CMDLINE : ECTO -D NAMLIST FILE1 FILE2"
             PRINT *, "RETRY..."
             STOP
          END IF
       ELSE
          DIFFMODE = 0_JPIM 
       ENDIF
       OPEN(IN,FILE=CN)
       PRINT *,'NAMELIST FILE ',TRIM(CN),' OPENED'
       READ(IN,NML=NAMNAM,IOSTAT=IR)
       REWIND IN
       READ(IN,NML=NAML,IOSTAT=IR)
       CLOSE(IN)
       !PRETRAITEMENT C ET L
       CALL CHK_WIND_FIELD(CKE)
       CALL CHK_WIND_FIELD(CVD)    
       DO J=2_JPIM+DIFFMODE,NARG-DIFFMODE
          CALL GETARG(J,CI)
          CALL DATA_FA_CAD(IR, IU, CI, ICAD, FLGF)
          CALL PRINT_DATA_FA(ICAD,CDEGR,'INFO.' // NAME_FILE(CI))
          IF (DIFFMODE == 1_JPIM) THEN
             CALL GETARG(J+1_JPIM,CID)
             CALL DATA_FA_CAD(IR, IUD, CID, ICADD, FLGF)
             CALL PRINT_DATA_FA(ICADD,CDEGR,'INFO.' // NAME_FILE(CID))
             IF ((ICAD /= ICADD).OR.(ICAD%TRONC /= ICADD%TRONC)) THEN
                PRINT *, "--> CADRES FICHIERS DIFFERENTS"
                STOP
             ENDIF
          ENDIF
          CALL FIELD_SELECTOR(ICAD%CHAMP(:)%NOMCH,CKE,LKE,POSIBKE)
          IF (ASSOCIATED(POSIBKE)) THEN
             SIZKE = SIZE(POSIBKE)
             ALLOCATE(TMP(1_JPIM:SIZKE/2_JPIM))
             TMP   = UV_WIND(POSIBKE)
             K     = COUNT(TMP(:)%NAME /= '')
             ALLOCATE(SKE(1_JPIM:K))
             SKE   = PACK(TMP,TMP(:)%NAME /= '')
             DEALLOCATE(TMP)
             NULLIFY(TMP)
             SIZKE = SIZE(SKE)           
          ELSE
             SIZKE = 0_JPIM
          END IF
          CALL FIELD_SELECTOR(ICAD%CHAMP(:)%NOMCH,CVD,LVD,POSIBVD)
          IF (ASSOCIATED(POSIBVD)) THEN
             SIZVD = SIZE(POSIBVD)
             ALLOCATE(TMP(1_JPIM:SIZVD/2_JPIM))
             TMP   = UV_WIND(POSIBVD)
             K     = COUNT(TMP(:)%NAME /= '')
             ALLOCATE(SVD(1_JPIM:K))
             SVD   = PACK(TMP,TMP(:)%NAME /= '')
             DEALLOCATE(TMP)
             NULLIFY(TMP)
             SIZVD = SIZE(SVD) 
          ELSE
             SIZVD = 0_JPIM
          END IF
          CALL FIELD_SELECTOR(ICAD%CHAMP(:)%NOMCH,C,L,POSIB)
          IF (ASSOCIATED(POSIB)) THEN
             SIZN    = SIZE(POSIB)
             ALLOCATE(TMPOSIB(1_JPIM:SIZN))
             TMPOSIB = POSIB
             DEALLOCATE(POSIB)
             NULLIFY(POSIB)
             ALLOCATE(POSIB(1_JPIM:SIZN+SIZKE+(2_JPIM*SIZVD)))
             POSIB(1_JPIM:SIZN)=TMPOSIB(1_JPIM:SIZN)
             DEALLOCATE(TMPOSIB)
             NULLIFY(TMPOSIB)
          ELSE
             SIZN = 0_JPIM
             ALLOCATE(POSIB(1_JPIM:SIZN+SIZKE+(2_JPIM*SIZVD)))
          END IF
          NBCHP  = SIZN+SIZKE+(2_JPIM*SIZVD)
          CNBCHP = NBCHP
          A='((1X,I6,1X),' // TRIM(CNBCHP) // '(1X,F18.10))' 
          B='((1X,A6,1X),' // TRIM(CNBCHP) // '(3X,A16))'
          IF (DIFFMODE == 1_JPIM) THEN
             CO = 'ECTO.' // TRIM(NAME_FILE(CI)) // '-' // TRIM(NAME_FILE(CID))
          ELSE
             CO = 'ECTO.' // TRIM(NAME_FILE(CI))
          ENDIF
          S = ELIPS_AREA(ICAD%TRONC%NMSMAX,ICAD%TRONC%NSMAX)             
          ALLOCATE(R(1_JPIM:NBCHP,0_JPIM:ICAD%TRONC%NMSMAX)) 
          CH : DO I=1_JPIM, SIZN 
             ALLOCATE(EN(1_JPIM:4_JPIM*S))
             FNAME = POSIB(I) 
             CALL FACILE(IR, IU, FNAME(1_JPIM:4_JPIM), 0_JPIM, FNAME(5_JPIM:LENCH), EN, .TRUE.)
             IF (DIFFMODE == 1_JPIM) THEN
                ALLOCATE(EN2(1_JPIM:4_JPIM*S))
                CALL FACILE(IR, IUD, FNAME(1_JPIM:4_JPIM), 0_JPIM, FNAME(5_JPIM:LENCH), EN2, .TRUE.)
                EN = EN - EN2
                DEALLOCATE(EN2)
             END IF
             PRINT *,FNAME," : ",SUM(EN*EN)
             R(I,:)   = ELIPS_NRJ(ICAD%TRONC%NMSMAX,ICAD%TRONC%NSMAX,EN)     
             DEALLOCATE(EN)
             FNAME    = POSIB(I)
             FNAME    = STR_REPCHAR(FNAME,".","_")
             POSIB(I) = FNAME
          END DO CH
          CHKE : DO I=1_JPIM, SIZKE
             ALLOCATE(EN(1_JPIM:4_JPIM*S))
             FNAME = SKE(I)%U 
             CALL FACILE(IR, IU, FNAME(1_JPIM:4_JPIM), 0_JPIM, FNAME(5_JPIM:LENCH), EN, .TRUE.)
             IF (DIFFMODE == 1_JPIM) THEN
                ALLOCATE(EN2(1_JPIM:4_JPIM*S))
                CALL FACILE(IR, IUD, FNAME(1_JPIM:4_JPIM), 0_JPIM, FNAME(5_JPIM:LENCH), EN2, .TRUE.)
                EN = EN - EN2
                DEALLOCATE(EN2)
             END IF
             R(I+SIZN,:) = ELIPS_NRJ(ICAD%TRONC%NMSMAX,ICAD%TRONC%NSMAX,EN)
             DEALLOCATE(EN)
             ALLOCATE(EN(1_JPIM:4_JPIM*S))
             FNAME = SKE(I)%V
             CALL FACILE(IR, IU, FNAME(1_JPIM:4_JPIM), 0_JPIM, FNAME(5_JPIM:LENCH), EN, .TRUE.)
             IF (DIFFMODE == 1_JPIM) THEN
                ALLOCATE(EN2(1_JPIM:4_JPIM*S))
                CALL FACILE(IR, IUD, FNAME(1_JPIM:4_JPIM), 0_JPIM, FNAME(5_JPIM:LENCH), EN2, .TRUE.)
                EN = EN - EN2
                DEALLOCATE(EN2)
             END IF
             R(I+SIZN,:) = (R(I+SIZN,:)+ELIPS_NRJ(ICAD%TRONC%NMSMAX,ICAD%TRONC%NSMAX,EN))/2.0_JPRB      
             DEALLOCATE(EN)
             FNAME         = 'KE'//SKE(I)%NAME
             FNAME         = STR_REPCHAR(FNAME,".","_")
             POSIB(I+SIZN) = FNAME
          END DO CHKE
          CHVD : DO I=1_JPIM, SIZVD
             ALLOCATE(EWT(1_JPIM:S))
             EWT=EWN2MN(ICAD%TRONC%NMSMAX,ICAD%TRONC%NSMAX,ICAD%EW%ONX,ICAD%EW%ONY)    
             ALLOCATE(EN(1_JPIM:4_JPIM*S))
             ALLOCATE(ENU(1_JPIM:4_JPIM*S))
             ALLOCATE(ENV(1_JPIM:4_JPIM*S))
             FNAME = SVD(I)%U 
             CALL FACILE(IR, IU, FNAME(1_JPIM:4_JPIM), 0_JPIM, FNAME(5_JPIM:LENCH), ENU, .TRUE.)
             IF (DIFFMODE == 1_JPIM) THEN
                ALLOCATE(EN2(1_JPIM:4_JPIM*S))
                CALL FACILE(IR, IUD, FNAME(1_JPIM:4_JPIM), 0_JPIM, FNAME(5_JPIM:LENCH), EN2, .TRUE.)
                ENU = ENU - EN2
                DEALLOCATE(EN2)
             END IF
             FNAME = SVD(I)%V 
             CALL FACILE(IR, IU, FNAME(1_JPIM:4_JPIM), 0_JPIM, FNAME(5_JPIM:LENCH), ENV, .TRUE.)
             IF (DIFFMODE == 1_JPIM) THEN
                ALLOCATE(EN2(1_JPIM:4_JPIM*S))
                CALL FACILE(IR, IUD, FNAME(1_JPIM:4_JPIM), 0_JPIM, FNAME(5_JPIM:LENCH), EN2, .TRUE.)
                ENV = ENV - EN2
                DEALLOCATE(EN2)
             END IF
             EN = VORTI(ENU,ENV,EWT)
             R(2*I+SIZN+SIZKE-1_JPIM,:) = ELIPS_NRJ(ICAD%TRONC%NMSMAX,ICAD%TRONC%NSMAX,EN)
             DEALLOCATE(EN)
             FNAME                        = 'VO'//SVD(I)%NAME
             FNAME                        = STR_REPCHAR(FNAME,".","_")
             POSIB(2*I+SIZN+SIZKE-1_JPIM) = FNAME
             ALLOCATE(EN(1_JPIM:4_JPIM*S))
             EN = DIVERG(ENU,ENV,EWT)
             R(2*I+SIZN+SIZKE,:) = ELIPS_NRJ(ICAD%TRONC%NMSMAX,ICAD%TRONC%NSMAX,EN)
             DEALLOCATE(EN)
             FNAME                 = 'DI'//SVD(I)%NAME
             FNAME                 = STR_REPCHAR(FNAME,".","_")
             POSIB(2*I+SIZN+SIZKE) = FNAME
             DEALLOCATE(ENU)
             DEALLOCATE(ENV)
          END DO CHVD
          CALL FAIRME(IR,IU,CUNKW)
          IF (DIFFMODE == 1_JPIM)  CALL FAIRME(IR,IUD,CUNKW)        
          IF (LLN) R = LOG(R)
          MNTC = MAX(0_JPIM,MNTRUNC)
          MXTC = MIN(ICAD%TRONC%NMSMAX,MXTRUNC)     
          H    = MXTC-MNTC+1_JPIM
          IF (LROW) THEN
             WIDF = MAX(LEN(TRIM(CI)),35_JPIM,18_JPIM+H*25_JPIM)
             OPEN(OU,FILE=CO,FORM=CFORM,RECL=WIDF)
             IF (DIFFMODE == 1_JPIM) THEN
                WRITE (OU,*) 'FILE NAME : ',TRIM(NAME_FILE(CI)),' - ',TRIM(NAME_FILE(CID))  
             ELSE          
                WRITE (OU,*) 'FILE NAME : ',TRIM(NAME_FILE(CI))  
             END IF
             WRITE (OU,*) 'NUMBER OF SELECTED ELLIPSES : ',H
             WRITE (OU,*) 'FROM : ',MNTC
             WRITE (OU,*) 'TO   : ',MXTC          
             WRITE (OU,*) 'TRUNCATION ON X : ',ICAD%TRONC%NMSMAX
             WRITE (OU,*) 'TRUNCATION ON Y : ',ICAD%TRONC%NSMAX               
             CNBCHP = H
             CA='((1X,A16,1X),' // TRIM(CNBCHP) // '(1X,F24.16))'
             CB='((1X,A16,1X),' // TRIM(CNBCHP) // '(12X,I3,10X))'
             IF (NBCHP > 0_JPIM ) THEN
                WRITE (OU,CB) '    ELLIPSES    ', (H,H=MNTC,MXTC) 
                WRITE (OU,*) 
                DO H = 1_JPIM,NBCHP
                   WRITE (OU,CA) POSIB(H),R(H,MNTC:MXTC)
                END DO
             ELSE
                WRITE (OU,*) '-----> NO VALID FIELDS <-----'
             ENDIF
          ELSE 
             WIDF = MAX(LEN(TRIM(CI)),35_JPIM,10_JPIM+NBCHP*25_JPIM)
             OPEN(OU,FILE=CO,FORM=CFORM,RECL=WIDF)
             IF (DIFFMODE == 1_JPIM) THEN
                WRITE (OU,*) 'FILE NAME : ',TRIM(NAME_FILE(CI)),' - ',TRIM(NAME_FILE(CID))  
             ELSE          
                WRITE (OU,*) 'FILE NAME : ',TRIM(NAME_FILE(CI))  
             END IF
             WRITE (OU,*) 'NUMBER OF SELECTED ELLIPSES : ',H
             WRITE (OU,*) 'FROM : ',MNTC
             WRITE (OU,*) 'TO   : ',MXTC                                  
             WRITE (OU,*) 'TRUNCATION ON X : ',ICAD%TRONC%NMSMAX
             WRITE (OU,*) 'TRUNCATION ON Y : ',ICAD%TRONC%NSMAX
             CNBCHP = NBCHP
             A = '((1X,I8,1X),' // TRIM(CNBCHP) // '(1X,F24.16))' 
             B = '((1X,A8,1X),' // TRIM(CNBCHP) // '(9X,A16))'
             IF (NBCHP > 0_JPIM ) THEN
                WRITE (OU,B) 'ELLIPSES',POSIB(1_JPIM:NBCHP)
                WRITE (OU,*)       
                DO H=MNTC,MXTC
                   WRITE (OU,A) H, R(1_JPIM:NBCHP,H)
                END DO
             ELSE
                WRITE (OU,*) '-----> NO VALID FIELDS <-----'
             ENDIF
          END IF
          DEALLOCATE(R) 
          CLOSE(OU)                                   
       END DO
    CASE DEFAULT
       PRINT*, "IL FAUT AU MOINS 2 ARGUMENTS."
       IRROR = -1_JPIM
    END SELECT
  END FUNCTION ECTO
END MODULE ECTOPLASM_MOD
