      SUBROUTINE BLACKTOVS(KSET)

!-------------------------------------------------------------------
!     Interface CNRM pour effectuer le "blacklisting" des tovs
!
!          PUECH Dominique   GMAP     15/OCT/1998
!
!     ***CALL BLACKTOVS(KSET)
!        KSET = numero du jeu d'observation
!        appel dans decis.F
!
!     appel externe :
!        CHDSTA   - CHANGE DATUM  STATUS
!-------------------------------------------------------------------

      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,
     &            NCMOTP   ,NCMNLV   ,NCMLAT   ,NCMMOR   ,
     &            NCMDPT   ,NCMLSQ   ,NCMHFLN  ,NCMOCH   ,
     &            NCMFHL   ,NCM11DS  ,NCM1DBST
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMESQN  ,NCMPPP   
      USE YOMLUN   , ONLY : NULOUT
      USE YOMOBSET , ONLY : MLNSET   ,MABNOB
      USE YOMCOCTP , ONLY : NSATEM   ,NGTHR1   ,NGTHR2
      USE YOMANCS  , ONLY : RDEGREES

      INTEGER,PARAMETER :: JPTCHAN=27
#include "fcobs.h"
#include "qabitu.h"

      INTEGER, INTENT(IN) :: KSET
      INTEGER :: JOBS, IABNOB, ICURPO, IRLN, IOBTYP, ICMDPT
      INTEGER :: ICMLSQ, INLV, IPOS, IBLN, JNLV, ILEV, ICMVNM
      INTEGER :: ISQN, ICMPPP, ICURPOP
      INTEGER :: IOCH, ICDT, IPO
      REAL :: ZMODOR, ZCMLAT, ZTS

      INTEGER :: IBL_TERRE(JPTCHAN)
      INTEGER :: IBL_MODORO(JPTCHAN)
      INTEGER :: IBL_MER(JPTCHAN)
      INTEGER :: IBL_NUAGEUX(JPTCHAN)
      INTEGER :: IBL_LAT(JPTCHAN)
      INTEGER :: IBL_SEAICE(JPTCHAN)
      INTEGER :: IBL_SET(JPTCHAN)

! initialisation par canal 0=ok  1=bl
!                   1  2  3  4  5  6  7  8  9 10 11 12 13 14
!                  15 16 17 18 19 20 21 22 23 24 25 26 27
      IBL_TERRE=(/  0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 1, 1,
     &		    1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 1 /)
      IBL_MODORO=(/ 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
     &              1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 1 /)
      IBL_MER=(/    0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0,
     &              0, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 1 /)
      IBL_NUAGEUX=(/0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
     &              1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 1 /)	       
      IBL_LAT=(/    0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
     &              1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 1 /)
      IBL_SEAICE=(/  0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 1, 1,
     &		    1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 1 /)
!*
!     ------------------------------------------------------------------

      IF(KSET.EQ.1)
     &WRITE(NULOUT,'('' *** BLACKLISTING DES TOVS '')')

! 
!     ------------------------------------------------------------------

! boucle sur le nombre d'enregistrements
! ============================================

      REPORT_LOOP: DO JOBS = 1,MLNSET(KSET)

        IBL_SET = 0

        IABNOB = MABNOB(JOBS,KSET)
        ICURPO = MOBPNT(IABNOB)  ! pointeur d'obs
        IRLN   = INTREA(ROBSAR(ICURPO+NCMRLN))

        IOBTYP = INTREA(ROBSAR(ICURPO+NCMOTP))
        IOCH   = INTREA(ROBSAR(ICURPO+NCMOCH))
        ICDT   = KBITLU(IOCH,1,10)
        IPO    = ICURPO+NCMFHL

        IF ( ICDT /= NGTHR1 .AND. ICDT/= NGTHR2 ) CYCLE REPORT_LOOP  ! TOVS uniquement

        ZMODOR = ROBSAR(ICURPO+NCMMOR) ! orography modele
        ZCMLAT = ROBSAR(ICURPO+NCMLAT)*RDEGREES ! latitude obs
        ICURPOP = ICURPO + INTREA(ROBSAR(ICURPO+NCMHFLN))
        ICMDPT = INTREA(ROBSAR(ICURPOP+NCMDPT)) ! couverture nuageuse
        ICMLSQ = INTREA(ROBSAR(ICURPOP+NCMLSQ)) ! indicateur de position
        ZTS    =  ROBSAR(IPO+NCM11DS+NCM1DBST-1)
        SELECT CASE (ICMLSQ) ! test position
        CASE(0)
         IBL_SET = IBL_SET + IBL_TERRE
         IF(ZMODOR > 1500) IBL_SET = IBL_SET + IBL_MODORO
        CASE(1)
         IBL_SET = IBL_SET + IBL_MER
         IF(ZTS < 271.45)  IBL_SET  = IBL_SET + IBL_SEAICE
        END SELECT
        IF(ICMDPT == 8) THEN
         IBL_SET = IBL_SET + IBL_NUAGEUX
         IF( ABS(ZCMLAT) < 30. ) IBL_SET = IBL_SET + IBL_LAT
        ENDIF

! boucle sur le nombre d'obs

        INLV = INTREA(ROBSAR(ICURPO+NCMNLV))
        IPOS = ICURPO + INTREA(ROBSAR(ICURPO+NCMHLN))
        IBLN = INTREA(ROBSAR(ICURPO+NCMBLN))

        DATUM_LOOP: DO JNLV = 1, INLV
          ILEV = IPOS+(JNLV-1)*IBLN
          ICMVNM = INTREA(ROBSAR(ILEV+NCMVNM))
          ISQN = INTREA(ROBSAR(ILEV+NCMESQN))

          IF(ICMVNM == NVNUMB(6)) THEN  ! traitement pwc
            CALL CHDSTA(ROBSAR(ICURPO+1),IRLN,ISQN,'BLACKLST')
            CYCLE DATUM_LOOP
          ENDIF

          IF(ICMVNM /= NVNUMB(50)) CYCLE DATUM_LOOP  ! TOVS uniquement

          ICMPPP = INTREA(ROBSAR(ILEV+NCMPPP))

! changement eventuel du status de la donnee

          IF( IBL_SET(ICMPPP) > 0 ) 
     &      CALL CHDSTA(ROBSAR(ICURPO+1),IRLN,ISQN,'BLACKLST')


        ENDDO DATUM_LOOP


      ENDDO REPORT_LOOP

      RETURN
      END SUBROUTINE BLACKTOVS
