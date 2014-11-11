        SUBROUTINE PROINDEX(KTRONC,IASMOG,ISPINDXG,ISPZERO)
!
!       BUT.
!      ------
!
!       INITIALISATION pour LAPLACE
!
!
!       METHODE.
!     ------------
!
!        SOUS-PROGRAMMES INTERNES.
!      ----------------------------
!
!
!
!        REFERENCE.
!     --------------
!                                SULAP
!
!        AUTEUR.
!        --------
!
!        Jean-Marc AUDOIN  CNRM/GMAP/EXT    5/8/98
!
!        MODIFICATIONS.
!        --------------
!------------------------------------------------------------------
!
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
      IMPLICIT NONE
!
      INTEGER(KIND=JPIM) :: KTRONC
!
      INTEGER(KIND=JPIM),DIMENSION(0:KTRONC)  :: IASMOG
      INTEGER(KIND=JPIM),DIMENSION(0:KTRONC)  :: ISPZERO
      INTEGER(KIND=JPIM),DIMENSION((KTRONC+1)*(KTRONC+1)) :: ISPINDXG
      INTEGER(KIND=JPIM) :: JM,INSM,I
      INTEGER(KIND=JPIM) :: JN
!
!
        INSM=1
        DO JM=0,KTRONC
          IASMOG(JM)=INSM
          INSM=INSM+(KTRONC+1-JM)*2
        ENDDO
!
          I=0
          DO JN=0,KTRONC
            DO JM=-JN,JN
              I=I+1
              IF (JM.LT.0) THEN
                ISPINDXG(I)=IASMOG(ABS(JM))+(JN-ABS(JM))*2+1
              ELSE
                ISPINDXG(I)=IASMOG(JM)+(JN-JM)*2
              ENDIF
            ENDDO
          ENDDO
!
!  Define imaginary m=0 positions.
!
        DO JN=0,KTRONC
          ISPZERO(JN)=1+JN*2+1
        ENDDO
!
        RETURN
        ENDSUBROUTINE PROINDEX
