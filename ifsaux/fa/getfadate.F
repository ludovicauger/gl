      PROGRAM GETFADATE

C Reads date and time form an FA file
C and prints it in the form
C     YYYYMMDDHH+RRRR


C
      PARAMETER(JPULEB=81)
      INTEGER IDATEF(11),IREP
      CHARACTER *16 CNMCA
      CHARACTER CFILE*256

      INTEGER IARGC,ONE
    
C
C     ---------------------------------------------------------------------
C
C        1.    Initialisation du nom du fichier et du cadre associe.
C              ----------------------------------------------------
C
      CNMCA='CADRE.STANDARD  '
      NARG=IARGC()
      IF(NARG.EQ.1) THEN
        CALL GETARG(1,CFILE)
      ELSE
        WRITE(0,'(a)') 'Usage: aft_time filename'
        CALL EXIT(1)
      ENDIF
C      
      IREP=1000
      INBARI=0
      INIMES=0
      INBARP=1
C

C        3.    Ouverture, lecture cadre et date du fichier.
C            -------------------------------------------
C
      CALL LFIFRA(.FALSE.)
      CALL FAITOU(IREP,JPULEB,.TRUE.,CFILE,'OLD',.TRUE.,.TRUE.,
     +            INIMES,INBARP,INBARI,CNMCA)
      CALL LFIMST(IREP,JPULEB,.FALSE.)
      CALL FADIES(IREP,JPULEB,IDATEF)
      CALL FAIRME(IREP,JPULEB,'UNKNOWN')
      
      IF (IDATEF(6).NE.1) CALL ABORT('ABORT: UNKNOWN TIME UNIT')
C                      
C  Write out the date
C
  900 FORMAT(I4,3I2.2,'+',I4.4)
      WRITE(*,900)IDATEF(1),IDATEF(2),IDATEF(3)
     + ,IDATEF(4),IDATEF(7)
      
      END
