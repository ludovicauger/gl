      SUBROUTINE DATEFA
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
C
      INTEGER JPULEB, JPULDA, JPULOUT
C
      PARAMETER(JPULEB=78,JPULDA=79,JPULOUT=6)
C
      INTEGER IREP, INBARI, INIMES, INBARP, ISS, IAA, IMM, IJJ, IHH
      INTEGER IDATEF(11)
C
      CHARACTER *16 CNMCA, CLNOMF, CDI*20
C
C        1.    Initialisations.
C              ---------------
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('DATEFA',0,ZHOOK_HANDLE)
 100  CONTINUE
C
      CNMCA='CADRE.STANDARD  '
      CLNOMF='deadstart       '
      IREP=1000
      INBARI=0
      INIMES=1
      INBARP=1
C
C        2.    Ouverture, lecture date du fichier.
C              ----------------------------------
 200  CONTINUE
C
      CALL FAITOU(IREP,JPULEB,.TRUE.,CLNOMF,'OLD',.TRUE.,.TRUE.,INIMES,
     +            INBARP,INBARI,CNMCA)
      CALL LFIMST(IREP,JPULEB,.FALSE.)
      CALL FALSIF(IREP,JPULEB,CDI)
      CALL FADIES(IREP,JPULEB,IDATEF)
      WRITE(JPULOUT,*) '   '
      WRITE(JPULOUT,*) ' Identificateur du fichier :    ',CDI
      WRITE(JPULOUT,*) '   '
      WRITE(JPULOUT,*) ' Article date lu :   ',IDATEF
      WRITE(JPULOUT,*) '   '
C
C        3.    Modification de la date du fichier.
C              ----------------------------------
 300  CONTINUE
C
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
C
C        4.    Fermeture fichier et fin.
C              ------------------------
 400  CONTINUE
C
 410  WRITE(JPULOUT,*)'   PB LECTURE fichier date --> RELANCER !!!'
 420  CALL FAIRME(IREP,JPULEB,'KEEP')
      IF (LHOOK) CALL DR_HOOK('DATEFA',1,ZHOOK_HANDLE)
      END
