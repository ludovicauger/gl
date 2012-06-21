SUBROUTINE BLACKSAT(KSET)

!-------------------------------------------------------------------
!     Interface CNRM pour effectuer le "blacklisting" 
!          des tovs et ers

!          PUECH Dominique   GMAP     15/OCT/1998

!     ***CALL BLACKSAT(KSET)
!        KSET = numero du jeu d'observation
!        appel dans decis.F

!     appel externe :

! Modifications
!     26/03/1999   preparation sat 205   D.Puech
!     06/07/1999   modif nom blakctovs -> blacksat
!                  traitement ers
!     03/04/2000   -hirs6 sur glace + adaptation F.R.
!     07/08/2001   traitement rad1C
!-------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDB
USE YOMCMHDR , ONLY : NCDTBP   ,NCDTOC
USE YOMVNMB  , ONLY : NVNUMB
USE YOMLUN   , ONLY : NULOUT
USE YOMOBSET , ONLY : MLNSET  
USE YOMCOCTP , ONLY : NSATEM   ,NGTHR1   ,NGTHR2    ,NGTHRB    ,&
            &NSCATT
USE YOMANCS  , ONLY : RDEGREES
USE YOMCTOBS , ONLY : ECLSMA


IMPLICIT NONE
INTEGER_M,PARAMETER :: JPTCHAN=47
#include "fcobs.h"
#include "qabitu.h"

INTEGER_M, INTENT(IN) :: KSET
INTEGER_M :: JOBS, IOBTYP, ICMDPT
INTEGER_M :: ICMLSQ, JNLV, ICMVNM
INTEGER_M :: ICMPPP, ISCPOS
INTEGER_M :: ICDT, IWINDOW_CH(0:30), ISSIOB, ICHOFF
INTEGER_M :: IP
REAL_B :: ZWCD(0:30), ZWCD_CH12, ZWCD_CH4, ZWCD_CH5
REAL_B :: ZMODOR, ZCMLAT, ZTS, ZCMLSQ
REAL_B :: ZTB(JPTCHAN), ZDP(JPTCHAN), ZVR(JPTCHAN)

! initialisations pour tovs
INTEGER_M :: IBL_TERRE(JPTCHAN)
INTEGER_M :: IBL_MODORO(JPTCHAN)
INTEGER_M :: IBL_MER(JPTCHAN)
INTEGER_M :: IBL_NUAGEUX(JPTCHAN)
INTEGER_M :: IBL_LAT(JPTCHAN)
INTEGER_M :: IBL_SEAICE(JPTCHAN)
INTEGER_M :: IBL_SET(JPTCHAN)
LOGICAL LFLAG


#include "openmp_obs.h"

! initialisation par canal 0=ok  1=bl
IBL_TERRE(:)=1
IBL_MODORO(:)=1
IBL_MER(:)=1
IBL_NUAGEUX(:)=1
IBL_LAT(:)=1
IBL_SEAICE(:)=1
LFLAG=.TRUE.

! num canaux        1  2  3  4  5  6  7  8  9 10 11 12 13 14
!                  15 16 17 18 19 20 21 22 23 24 25 26 27
IBL_TERRE(1:27)=(/  1, 0, 0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 1, 1,&
              &     1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 1 /)
IBL_MODORO(1:27)=(/ 1, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,&
              &     1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 1 /)
IBL_MER(1:27)=(/    1, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0,&
              &     0, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 1 /)
IBL_NUAGEUX(1:27)=(/1, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,&
              &     1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 1 /)
IBL_LAT(1:27)=(/    1, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,&
              &     1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 1 /)
IBL_SEAICE(1:27)=(/ 1, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1,&
              &     1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 1 /)
 
! Blacklist all HIRS !!!!
!IBL_TERRE(1:27)=(/  1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,&
!              &     1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1 /)
!IBL_MODORO(1:27)=(/ 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,&
!              &     1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1 /)
!IBL_MER(1:27)=(/    1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,&
!              &     1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1 /)
!IBL_NUAGEUX(1:27)=(/1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,&
!              &     1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1 /)
!IBL_LAT(1:27)=(/    1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,&
!              &     1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1 /)
!IBL_SEAICE(1:27)=(/ 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,&
!              &     1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1 /)
! And search for "Blacklist all HIRS !!!!"


! num canaux             28 29 30 31 32 33 34 35 36 37 38 39 40 41 42
! amsua                   1  2  3  4  5  6  7  8  9 10 11 12 13 14 15 
IBL_TERRE(28:42)     =(/  1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1 /)
IBL_MODORO(28:42)    =(/  1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1, 1 /)
IBL_MER(28:42)       =(/  1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1 /)
IBL_SEAICE(28:42)    =(/  1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1, 1 /)
IBL_NUAGEUX(28:42)   =(/  1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 1, 1, 1 /)
IBL_LAT(28:42)       =(/  1, 1, 1, 1, 0, 0, 0, 1, 0, 0, 0, 0, 1, 1, 1 /)
!*
!     ------------------------------------------------------------------

IF(KSET == 1)WRITE(NULOUT,'('' *** BLACKLISTING DES TOVS et ERS '')')

IWINDOW_CH(:) = 0
IWINDOW_CH(0) = 8
IWINDOW_CH(3) = 4

!     ------------------------------------------------------------------

! boucle sur le nombre d'enregistrements
! ============================================

REPORT_LOOP: DO JOBS = 1,MLNSET(KSET)

  IOBTYP = MOBHDR(JOBS,MDBOTP)
  ICDT = KBITLU(MOBHDR(JOBS,MDBOCH),1,10)

! traitement des tovs
!------------------------
  IF ( ICDT == NGTHR1 .OR. ICDT == NGTHR2 ) THEN  ! traitement TOVS

    IBL_SET = 0
    ZMODOR = ROBHDR(JOBS,MDBMOR) ! orography modele
    ZCMLAT = ROBHDR(JOBS,MDBLAT)*RDEGREES ! latitude obs
    ICMDPT = SATHDR(JOBS,MDBDPT) ! couverture nuageuse
    ICMLSQ = SATHDR(JOBS,MDBLSQ) ! indicateur de position
    ZTS    = SATHDR(JOBS,MDB1DBST)
    SELECT CASE (ICMLSQ) ! test position
    CASE(0)
      IBL_SET = IBL_SET + IBL_TERRE
      IF(ZMODOR > 1500) IBL_SET = IBL_SET + IBL_MODORO
    CASE(1)
      IBL_SET = IBL_SET + IBL_MER
      IF(ZTS < 271.45_JPRB)  IBL_SET  = IBL_SET + IBL_SEAICE
    END SELECT
    IF(ICMDPT == 8) THEN
      IBL_SET = IBL_SET + IBL_NUAGEUX
      IF( ABS(ZCMLAT) < 30._JPRB ) IBL_SET = IBL_SET + IBL_LAT
    ENDIF
! boucle sur le nombre d'obs

    DATUM_LOOP: DO JNLV = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
      ICMVNM = MOBODY(JNLV,MDBVNM)

      IF(ICMVNM == NVNUMB(6)) THEN  ! traitement pwc
        MOBODY(JNLV,MDBDSTA)=ICHSTAT_BLACKLST(MOBODY(JNLV,MDBDSTA))
        CYCLE DATUM_LOOP
      ENDIF

      IF(ICMVNM /= NVNUMB(50)) CYCLE DATUM_LOOP  ! TOVS uniquement
      ICMPPP = ROBODY(JNLV,MDBPPP)
! changement eventuel du status de la donnee
      IF( IBL_SET(ICMPPP) > 0 )&
       & MOBODY(JNLV,MDBDSTA)=ICHSTAT_BLACKLST(MOBODY(JNLV,MDBDSTA))
    ENDDO DATUM_LOOP

  ELSE IF ( ICDT == NGTHRB ) THEN

    IBL_SET = 0
!   IP=0
    ZMODOR = ROBHDR(JOBS,MDB1BCP2A) ! orography modele
    ZCMLAT = ROBHDR(JOBS,MDBLAT)*RDEGREES ! latitude obs
    ZCMLSQ = ROBHDR(JOBS,MDB1BCP1A) ! model land-sea mask : 0=sea
    IF (ZCMLSQ.LT.0.1) THEN
      ICMLSQ = 0                 ! mer
    ELSE
      ICMLSQ = 1                 ! terre
    ENDIF
    ZTS    = ROBHDR(JOBS,MDB1BCP3A)

    ISCPOS = SATHDR(JOBS,MDBFOVA) ! position de scan
    ISSIOB = MOBHDR(JOBS,MDBSSIA)


    ZWCD = 1000000.0_JPRB
    IF(ISSIOB.NE.0.AND.ISSIOB.NE.3) WRITE(0,*) 'PB in ISSIOB'
    IF (ISSIOB.EQ.0) THEN
    IF(ISCPOS.LT.1.OR.ISCPOS.GT.56) WRITE(0,*) 'PB in MDBFOVA '
    ELSEIF (ISSIOB.EQ.3) THEN
    IF(ISCPOS.LT.1.OR.ISCPOS.GT.30) WRITE(0,*) 'PB in MDBFOVA '
    ENDIF
! boucle sur le nombre d'obs (canaux) pour initialisation 

    DATUM_INIT_CHECK: DO JNLV = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
       ICMPPP = ROBODY(JNLV,MDBPPP)
       IF(ICMPPP == IWINDOW_CH(ISSIOB)) THEN
          ZWCD(ISSIOB) = ROBODY(JNLV,MDBOMF)
       ENDIF
!  Evaluate Obs-guess departure for HIRS channels 12, 4, 5 and 6
       IF (ISSIOB == 0) THEN
          IF (ICMPPP == 12) THEN
            ZWCD_CH12= ROBODY(JNLV,MDBOMF)
          ENDIF
          IF (ICMPPP == 4) THEN
            ZWCD_CH4= ROBODY(JNLV,MDBOMF)
          ENDIF
          IF (ICMPPP == 5) THEN
            ZWCD_CH5= ROBODY(JNLV,MDBOMF)
          ENDIF
       ENDIF
       ZTB(ICMPPP)=ROBODY(JNLV,MDBVAR)-ROBODY(JNLV,MDBOMF)
       ZVR(ICMPPP)=ROBODY(JNLV,MDBVAR)
       ZDP(ICMPPP)=ROBODY(JNLV,MDBOMF)
    ENDDO DATUM_INIT_CHECK

    IF (LFLAG) THEN

!   Tests on HIRS channels

     IF (ISSIOB == 0 ) THEN
        IF (ICMLSQ == 1) THEN
          IBL_SET(1:19) = IBL_SET(1:19) + IBL_TERRE(1:19)
          IF(ZMODOR > 1500) IBL_SET(1:19) = &
                         &  IBL_SET(1:19) + IBL_MODORO(1:19)
        ENDIF
        IF (ICMLSQ == 0 ) THEN
          IBL_SET(1:19) = IBL_SET(1:19) + IBL_MER(1:19)
          IF(ZTS < 271.45_JPRB) IBL_SET(1:19) = &
                         &  IBL_SET(1:19) + IBL_SEAICE(1:19)
        ENDIF
        IF ( ZWCD(ISSIOB) < -1.0_JPRB ) THEN
           IBL_SET(1:19) = IBL_SET(1:19) + IBL_NUAGEUX(1:19)
           IF( ABS(ZCMLAT) < 30._JPRB ) IBL_SET(1:19) = &
                         &  IBL_SET(1:19) + IBL_LAT(1:19)
        ENDIF
        IF (ZWCD_CH12 < -10.0_JPRB) THEN
           IBL_SET(1:19) = IBL_SET(1:19) + IBL_NUAGEUX(1:19)
        ENDIF
        IF ( (ZWCD_CH12 < -10.0_JPRB) .OR. &
         &  ((ABS(ZWCD_CH4) > 1.0_JPRB).AND.&
            (ABS(ZWCD_CH5) > 1.0_JPRB))) THEN
            IBL_SET(1:19) = IBL_SET(1:19) + IBL_NUAGEUX(1:19)
            IBL_SET(12)=1
            IF( ABS(ZCMLAT) < 30._JPRB ) IBL_SET(1:19) = &
                         &  IBL_SET(1:19) + IBL_LAT(1:19)
        ENDIF
        IF (ZWCD_CH4 < -1.0_JPRB) THEN
            IBL_SET(1:19)=1
            IBL_SET(2) = 0
        ENDIF
! Blacklist all HIRS !!!!
!       IBL_SET(1:19)=1
! Blacklist all HIRS !!!!
     ENDIF

!   Tests on AMSUA channels
!   3 Pixels on each scan edge are eliminated

     IF (ISSIOB == 3 ) THEN
       IF ((ISCPOS.LE.3) .OR. (ISCPOS.GE.28)) THEN
             IBL_SET(28:42)=1
       ELSE
         IF (ICMLSQ == 1) THEN
           IBL_SET(28:42)=IBL_SET(28:42)+IBL_TERRE(28:42)
           IF (ZMODOR >  500) IBL_SET(32)=IBL_SET(32)+IBL_MODORO(32)
           IF (ZMODOR > 1500) IBL_SET(33)=IBL_SET(33)+IBL_MODORO(33)
         ENDIF

         IF (ICMLSQ == 0) THEN
           IBL_SET(28:42)=IBL_SET(28:42)+IBL_MER(28:42)
           IF (ZTS < 271.45_JPRB) IBL_SET(28:42)=&
                                & IBL_SET(28:42)+IBL_SEAICE(28:42)
         ENDIF
 
         IF (ABS(ZWCD(ISSIOB)) > 1.5) THEN
           IBL_SET(28:42)=IBL_SET(28:42)+IBL_NUAGEUX(28:42)
           IF (ABS(ZCMLAT) <= 30.) THEN
             IBL_SET(28:42)=IBL_SET(28:42)+IBL_LAT(28:42)
           ENDIF
         ENDIF

       ENDIF
     ENDIF
    ENDIF

! boucle sur le nombre d'obs

    DATUM_LOOP2: DO JNLV = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
      ICMVNM = MOBODY(JNLV,MDBVNM)

      IF(ICMVNM == NVNUMB(6)) THEN  ! traitement pwc
        MOBODY(JNLV,MDBDSTA)=ICHSTAT_BLACKLST(MOBODY(JNLV,MDBDSTA))
        CYCLE DATUM_LOOP2
      ENDIF

      IF (ISSIOB == 0 ) THEN
        ICHOFF=0
      ELSEIF (ISSIOB == 1 ) THEN
        ICHOFF=20
      ELSEIF (ISSIOB == 2 ) THEN
        ICHOFF=24
      ELSEIF (ISSIOB == 3 ) THEN
        ICHOFF=27
      ENDIF

      IF(ICMVNM /= NVNUMB(50)) CYCLE DATUM_LOOP2  ! TOVS uniquement
      ICMPPP = ROBODY(JNLV,MDBPPP)


!   CHECK BACKGROUND AND MEASURED TB

      IF  ((ZTB(ICMPPP) < 150_JPRB) .OR. &
                 & (ZTB(ICMPPP) > 350_JPRB)) THEN
           WRITE(NULOUT, *) 'BACKGROUND TB PROBLEM !'
           IBL_SET(ICMPPP+ICHOFF)=1 ! channel  eliminated
      ELSEIF ((ZVR(ICMPPP) < 150_JPRB) .OR. &
                 & (ZVR(ICMPPP) > 350_JPRB)) THEN
           WRITE(NULOUT, *) 'MEASUREMENT  PROBLEM !'
           IBL_SET(ICMPPP+ICHOFF)=1 ! channel  eliminated
      ELSEIF (ABS(ZDP(ICMPPP)) > 20_JPRB) THEN
           IBL_SET(ICMPPP+ICHOFF)=1 ! channel  eliminated
      ENDIF

! changement eventuel du status de la donnee
      IF( IBL_SET(ICMPPP+ICHOFF) > 0 )&
       &MOBODY(JNLV,MDBDSTA)=ICHSTAT_BLACKLST(MOBODY(JNLV,MDBDSTA))
    ENDDO DATUM_LOOP2


! traitement ers
!--------------------
!x  ELSE IF ( IOBTYP == NSCATT ) THEN   ! traitement ERS
!x    IF(ECLSMA(IABNOB) > 0.1)&
!x     &CALL CHRSTA(ROBSAR(ICURPO+1),IRLN,'BLACKLST')
  ENDIF
ENDDO REPORT_LOOP

RETURN
END SUBROUTINE BLACKSAT
