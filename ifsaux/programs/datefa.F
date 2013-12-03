      SUBROUTINE DATEFA
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!
      INTEGER(KIND=JPIM),PARAMETER :: JPULEB=78
      INTEGER(KIND=JPIM),PARAMETER :: JPULDA=79
      INTEGER(KIND=JPIM),PARAMETER :: JPULOUT=6
!
      INTEGER(KIND=JPIM) :: IREP, INBARI, INIMES, INBARP
      INTEGER(KIND=JPIM) :: ISS, IAA, IMM, IJJ, IHH
      INTEGER(KIND=JPIM) :: IDATEF(11)
!
      CHARACTER(LEN=16) :: CNMCA, CLNOMF
      CHARACTER(LEN=20) :: CDI
!
!        1.    Initialisations.
!              ---------------
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('DATEFA',0,ZHOOK_HANDLE)
 100  CONTINUE
!
      CNMCA='CADRE.STANDARD  '
      CLNOMF='deadstart       '
      IREP=1000
      INBARI=0
      INIMES=1
      INBARP=1
!
!        2.    Ouverture, lecture date du fichier.
!              ----------------------------------
 200  CONTINUE
!
      CALL FAITOU(IREP,JPULEB,.TRUE.,CLNOMF,'OLD',.TRUE.,.TRUE.,INIMES, &
     &            INBARP,INBARI,CNMCA)
      CALL LFIMST(IREP,JPULEB,.FALSE.)
      CALL FALSIF(IREP,JPULEB,CDI)
      CALL FADIES(IREP,JPULEB,IDATEF)
      WRITE(JPULOUT,*) '   '
      WRITE(JPULOUT,*) ' Identificateur du fichier :    ',CDI
      WRITE(JPULOUT,*) '   '
      WRITE(JPULOUT,*) ' Article date lu :   ',IDATEF
      WRITE(JPULOUT,*) '   '
!
!        3.    Modification de la date du fichier.
!              ----------------------------------
 300  CONTINUE
!
      OPEN(UNIT=JPULDA,FILE='fdate',FORM='FORMATTED')
      READ(JPULDA,FMT=310,END=410) ISS
      READ(JPULDA,FMT=310,END=410) IAA
      READ(JPULDA,FMT=310,END=410) IMM
      READ(JPULDA,FMT=310,END=410) IJJ
      READ(JPULDA,FMT=310,END=410) IHH
      CLOSE(JPULDA)
 310  FORMAT(I2)
      IDATEF(1)=ISS*100+IAA
      IDATEF(2)=IMM
      IDATEF(3)=IJJ
      IDATEF(4)=IHH
      CALL FANDAR(IREP,JPULEB,IDATEF)
      WRITE(JPULOUT,*) ' Nouvel article date :   ',IDATEF
      WRITE(JPULOUT,*) '   '
      GOTO 420
!
!        4.    Fermeture fichier et fin.
!              ------------------------
 400  CONTINUE
!
 410  WRITE(JPULOUT,*)'   PB LECTURE fichier date --> RELANCER !!!'
 420  CALL FAIRME(IREP,JPULEB,'KEEP')
      IF (LHOOK) CALL DR_HOOK('DATEFA',1,ZHOOK_HANDLE)
      ENDSUBROUTINE DATEFA
