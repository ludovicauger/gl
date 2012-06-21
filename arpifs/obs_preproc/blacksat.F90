SUBROUTINE BLACKSAT(KSET)

!-------------------------------------------------------------------
!     Interface CNRM pour effectuer le "blacklisting" 
!          des tovs et ers

!          PUECH Dominique   GMAP     15/OCT/1998

!     ***CALL BLACKSAT(KSET)
!        KSET = numero du jeu d'observation
!        appel dans decis.F

!     appel externe :
!        CHDSTA   - CHANGE DATUM  STATUS

! Modifications
!     26/03/1999   preparation sat 205   D.Puech
!     06/07/1999   modif nom blakctovs -> blacksat
!                  traitement ers
!     03/04/2000   -hirs6 sur glace + adaptation F.R.
!-------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDB    , ONLY : MLNKH2B  ,ROBHDR   ,MOBHDR   ,ROBODY   ,MOBODY   ,&
      &     SATHDR   ,MDBOTP   ,MDBLAT   ,MDBMOR   ,MDB1DBST ,MDBVNM   ,&
      &     MDBDPT   ,MDBLSQ   ,MDBOCH   ,MDBESQN  ,MDBDSTA  ,MDBPPP
USE YOMCMHDR , ONLY : NCDTBP   ,NCDTOC
USE YOMVNMB  , ONLY : NVNUMB
USE YOMLUN   , ONLY : NULOUT
USE YOMOBSET , ONLY : MLNSET  
USE YOMCOCTP , ONLY : NSATEM   ,NGTHR1   ,NGTHR2    ,&
            &NSCATT
USE YOMANCS  , ONLY : RDEGREES
USE YOMCTOBS , ONLY : ECLSMA


IMPLICIT NONE
INTEGER_M,PARAMETER :: JPTCHAN=47
#include "fcobs.h"
#include "qabitu.h"

INTEGER_M, INTENT(IN) :: KSET
INTEGER_M :: JOBS, IOBTYP, ICMDPT
INTEGER_M :: ICMLSQ, JNLV, ILEV, ICMVNM
INTEGER_M :: ISQN, ICMPPP, ICURPOP
INTEGER_M :: ICDT
REAL_B :: ZMODOR, ZCMLAT, ZTS

! initialisations pour tovs
INTEGER_M :: IBL_TERRE(JPTCHAN)
INTEGER_M :: IBL_MODORO(JPTCHAN)
INTEGER_M :: IBL_MER(JPTCHAN)
INTEGER_M :: IBL_NUAGEUX(JPTCHAN)
INTEGER_M :: IBL_LAT(JPTCHAN)
INTEGER_M :: IBL_SEAICE(JPTCHAN)
INTEGER_M :: IBL_SET(JPTCHAN)

! initialisation par canal 0=ok  1=bl
IBL_TERRE(:)=1
IBL_MODORO(:)=1
IBL_MER(:)=1
IBL_NUAGEUX(:)=1
IBL_LAT(:)=1
IBL_SEAICE(:)=1

! num canaux        1  2  3  4  5  6  7  8  9 10 11 12 13 14
!                  15 16 17 18 19 20 21 22 23 24 25 26 27
IBL_TERRE(1:27)=(/  0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 1, 1,&
              &     1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 1 /)
IBL_MODORO(1:27)=(/ 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,&
              &     1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 1 /)
IBL_MER(1:27)=(/    0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0,&
              &     0, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 1 /)
IBL_NUAGEUX(1:27)=(/0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,&
              &     1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 1 /)
IBL_LAT(1:27)=(/    0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,&
              &     1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 1 /)
IBL_SEAICE(1:27)=(/ 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1,&
              &     1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 1 /)

! num canaux        28 29 30 31 32 33 34 35 36 37 38 39 40 41 42
! amsua              1  2  3  4  5  6  7  8  9 10 11 12 13 14 15 
IBL_TERRE(28:42)=(/  1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1 /)
IBL_MODORO(28:42)=(/ 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1 /)
IBL_MER(28:42)=  (/  1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1 /)
IBL_NUAGEUX(28:42)=(/1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1 /)
IBL_LAT(28:42)=(/    1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 1, 1 /)
IBL_SEAICE(28:42)=(/ 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1 /)
!*
!     ------------------------------------------------------------------

IF(KSET == 1)WRITE(NULOUT,'('' *** BLACKLISTING DES TOVS et ERS '')')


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
      ISQN = MOBODY(JNLV,MDBESQN)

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

! traitement ers
!--------------------
!x  ELSE IF ( IOBTYP == NSCATT ) THEN   ! traitement ERS
!x    IF(ECLSMA(IABNOB) > 0.1)&
!x     &CALL CHRSTA(ROBSAR(ICURPO+1),IRLN,'BLACKLST')
  ENDIF

ENDDO REPORT_LOOP

RETURN
END SUBROUTINE BLACKSAT
