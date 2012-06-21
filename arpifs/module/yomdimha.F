      MODULE YOMDIMHA

      IMPLICIT NONE
      SAVE

!*
!      YOMDIMHA DESCRIPTION OF HALO OF OBSERVATIONS

!        D. PARADIS   METEO-FRANCE     10/10/97


!     NAME       TYPE     MEANING
!     ----       ----     -------

!     NOBSTOTHA   I         : TOTAL NUMBER OF HALO's OBS ON EACH PROC
!
!     NOBSTOTHA2  I         : NUMBER OF HALO's OBS AFTER SELECTION ON MYPROC
!
!     NOBSLENHA   I         : TOTAL LENGTH OF HALO's OBS ON MYPROC
!
!     NOBSMXLHA   I         : MAX LENGTH OF ONE OBSERVATION ON MYPROC
!
!     NOBSHADDR1  I      (1): NUMBER OF SYNOP IN THE HALO
!                        (2):           AIREP
!                        (3):           SATOB
!                        (4):           DRIBU
!                        (5):           TEMP
!                        (6):           PILOT
!                        (7):           SATEM, WITHOUT TOVS
!                        (8):           PAOB
!                        (9):           SCATT
!                       (10):           RAWRA
!                       (11):           TOVS
!
!     NOBSHADDR2  I      (1): ID OF SATELLITE X
!                        (2): ID OF SATELLITE Y
!                        (3): ID OF SATELLITE Z
!                        (4): ID OF SATELLITE P
!                        (5): ID OF SATELLITE R
!                        (6): ID OF SATELLITE Q
!                        (7): NUMBER OF MESSAGES FROM SAT X IN THE HALO
!                        (8): NUMBER OF MESSAGES FROM SAT Y IN THE HALO
!                        (9): NUMBER OF MESSAGES FROM SAT Z IN THE HALO
!                       (10): NUMBER OF MESSAGES FROM SAT P IN THE HALO
!                       (11): NUMBER OF MESSAGES FROM SAT R IN THE HALO
!                       (12): NUMBER OF MESSAGES FROM SAT Q IN THE HALO

      INTEGER , ALLOCATABLE :: NOBSTOTHA(:)
      INTEGER  NOBSLENHA, NOBSMXLHA, NOBSTOTHA2
      INTEGER  NOBSHADDR1(11), NOBSHADDR2(12)

!     ------------------------------------------------------------------

      END MODULE YOMDIMHA
