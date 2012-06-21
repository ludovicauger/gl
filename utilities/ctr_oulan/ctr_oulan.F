      PROGRAM CTR_OUL

!=====================================================================
!  Objet  : controle des nombres d'observations demandées dans OULAN
!  Auteur : Ph. Caille    CNRM/GMAP/Coope
!---------------------------------------------------------------------
!  07/11/2002 : V01 
!=====================================================================


      CHARACTER CL_ART*100,CL_PBS(100)*100,CL_DATE*50,CL_HEURE*50
      CHARACTER CL_ALERTE*44

      CL_ALERTE = ' ATTENTION : le nombre de messages demandes '

      OPEN (11,FILE='OULOUTPUT',FORM='FORMATTED',STATUS='OLD')

      I_NB_PBS = 0

      DO J=1,7
        READ (11,'(A100)',END=3) CL_ART
      ENDDO
      READ (11,'(A50)',END=3) CL_DATE
      READ (11,'(A50)',END=3) CL_HEURE

1     READ (11,'(A100)',ERR=2,END=3) CL_ART
      IBUG = 0
      IF ( CL_ART(1:44).EQ.CL_ALERTE ) IBUG = 1
      IF ( IBUG.EQ.1 ) THEN
        I_NB_PBS = I_NB_PBS + 1
        CL_PBS(I_NB_PBS) = CL_ART
      ENDIF
2     GOTO 1
3     CLOSE (11)

      IF ( I_NB_PBS.NE.0 ) THEN
        OPEN (11,FILE='PBS_OULAN',FORM='FORMATTED',STATUS='NEW')
        WRITE (11,4)
        WRITE (11,'(A50)') CL_DATE
        WRITE (11,'(A50)') CL_HEURE
        WRITE (11,4)
        DO J=1,I_NB_PBS
          WRITE (11,'(A100)') CL_PBS(J)
        ENDDO
        WRITE (11,4)
        CLOSE (11)
4       FORMAT(/)
      ENDIF

      STOP
      END

