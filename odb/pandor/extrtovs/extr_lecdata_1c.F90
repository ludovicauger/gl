!#####################################################################
!
!  Objet : Recuperation des donnees CMAFOC utiles
!          Lecture fichier "data_tovs"
!
!  Modules :
!     EXTR_LEC          12/97
!     EXTR_LECDATA_0    12/97
!     EXTR_LECARCH      12/97
!
!  Auteur : Puech D.   CNRM/GMAP/AAD
!
!=====================================================================
!
! Modifications
!  21/05/1999 : V03 : passage a 43 niveaux
!  18/06/1999 : V03 : changement adresse biais =f(IRESUP)
!  09/08/1999 : V03 : lecture predicteurs sur NCM1BCP9-12
!  29/09/1999 : V04 : separation DATA_TOVS et Tb
!
!#####################################################################


      SUBROUTINE EXTR_LEC_1C(KNUMSAT,KSENSOR,KSECX,ROBUTI,KCRD)

!=====================================================================
!  Objet : Lecture des donnees tovs obs et residus et infos
!
!     Entrees : KNUMSAT = numero satellite
!               PREF_NEW = date milieu periode, heure, nb tovs
!               PTOVS_NEW = reseaux tovs
!     Sortie  : KCRD = KCRD = 0:ok   1:Pb
!
!  Appel :
!      extr_impr.f : EXTR_IMPR_1
!---------------------------------------------------------------------
! 25/10/1999 : V03 : altitude orographie modele
!=====================================================================

!  - 0 -  Declaration et initialisation des variables

USE PARKIND1, ONLY : JPRB
USE EXTR_MODULE_1C
USE YOMCOCTP, ONLY : NGTHRB
USE YOMVNMB, ONLY : NVNUMB
USE YOMDB
USE VARNO_MODULE, ONLY : VARNO
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

      IMPLICIT NONE

      INTEGER, INTENT(IN) :: KNUMSAT,KSENSOR
      REAL, INTENT (INOUT) :: ROBUTI(40000,1000)
      INTEGER, INTENT(OUT) :: KCRD
      REAL RSAT(NBMOCMA)
      REAL(KIND=JPRB) :: ZHOOK_HANDLE

      INTEGER IOBPNT(NBMOCMA)
      INTEGER JOBS
      CHARACTER CLSAT*3
      INTEGER :: KSECX,IC,ID,ID1,ID2,IDD,IH,IHH,IMM,IMN,ISS,JO,JW,JSR
      INTEGER :: INBMES,ISATID,ISCAN,ISENSOR,ITPM,IVNM,IYYYY
      INTEGER :: NCMFBL,NCMTORB,KROSRES

#include "openmp_obs.h"

      IF (LHOOK) CALL DR_HOOK('EXTR_LEC_1C',0,ZHOOK_HANDLE)
      KCRD=0
      INBMES=0
      NBTOVS=0
! definitions non initialisees dans mandalay - yomcmbdy
      NCMFBL=20
      NCMTORB=2

!  - 1 -  Lecture et impression des donnees generales

      ID=NDATRESO                              ! mid-period date
      IH=NHRESO                                ! mid-period hour
      DO JSR=1,NBSATCMA
        IF(KNUMSAT == NTSAT(JSR)) THEN
            INBMES=NTNBOBSAT(JSR)
        ENDIF
      ENDDO
!     CALL EXTR_IMPR_1C_1(KNUMSAT,ID,IH,INBMES)
!TEST      IF(INBMES == 0) GOTO 901

!  - 2 -  recuperation des adresses des donnees utiles

!     IRESUPD=MOBDD1(NCD1NPU,1)
!     I0SATEM=MPROTP(NSATEM)

!     INBTOVS=0
!     DO JO=1,MNBOTP(NSATEM)
!       IADO=MOBPNT(I0SATEM+JO)  ! adresse obs
!       IOCH=INT(ROBSAR(IADO+NCMOCH))   ! caracteristique obs
!       ITPM=KBITLU(IOCH,1,10)          ! decodage carac.
!       CLSAT=CHAR( INT(ROBSAR(IADO+NCMSID6)) ) //
!    &        CHAR( INT(ROBSAR(IADO+NCMSID7)) ) //
!    &        CHAR( INT(ROBSAR(IADO+NCMSID8)) )

!       READ(CLSAT,'(I3)') ISATCMA

!IF ( ( (ITPM == NGTHR1) .OR.  (ITPM == NGTHR2) )
!    &  .OR. ( (ITPM == NGTHRB) .AND. (KNUMSAT == ISATCMA) )
!    &                   ) THEN
!           INBTOVS=INBTOVS+1
!           RSAT(INBTOVS)=FLOAT(ISATCMA)
!           IOBPNT(INBTOVS)=IADO
!       ENDIF
!     ENDDO

!     IF(INBTOVS == 0      ) THEN
!       KCRD=1
!       GOTO 900
!     ENDIF
!     IF(INBTOVS /= INBMES ) GOTO 902

!  - 3 - recuperation des donnees

      WRITE(*,*)'INBOBS ',INBOBS
      JO=0
      lecobs : DO JOBS=1,INBOBS
!*AF        ISATID=ROBHDR(JOBS,MDB_IDENT_AT_HDR)
        ISATID=ROBHDR(JOBS,MDB_SATID_AT_SAT)
        ISENSOR=ROBHDR(JOBS,MDBSSIA)
        ITPM=INT(ROBHDR(JOBS,MDB_CODETYPE_AT_HDR))

! check that sensor is OK
        IF ( (ITPM == NGTHRB)    .AND. &
             (ISATID == KNUMSAT) .AND. (ISENSOR == KSENSOR) ) THEN
          JO=JO+1
          ROBUTI(JO,7+6)=FLOAT(ISATID)
          ROBUTI(JO,8+6)=FLOAT(ISENSOR)
        ELSE
          CYCLE lecobs
        ENDIF

! date et heure
        ID1=INT(ROBHDR(JOBS,MDBDAT))
        ID2=INT(ROBHDR(JOBS,MDBETM))
        IYYYY=ID1/10000         ! year
        IMM=(ID1-IYYYY*10000)/100  ! month
        IDD=(ID1-IYYYY*10000-IMM*100)  ! day
        ROBUTI(JO,16+6)=IYYYY
        ROBUTI(JO,17+6)=IMM
        ROBUTI(JO,18+6)=IDD

        IHH=ID2/10000         ! hour
        IMN=(ID2-IHH*10000)/100                  ! minute
        ISS=(ID2-IHH*10000-IMN*100)         ! second
        ROBUTI(JO,19+6)=IHH
        ROBUTI(JO,20+6)=IMN
        ROBUTI(JO,21+6)=ISS
! position geographique lat, lon
        ROBUTI(JO,22+6)=ROBHDR(JOBS,MDBLAT)*180./PI
        ROBUTI(JO,23+6)=ROBHDR(JOBS,MDBLON)*180./PI
! indic terrain - nuages - angle - zsurf - ozone
!       IHFLN=INT(ROBSAR(IADO+NCMHFLN))
!       IADOP=IADO+IHFLN
!       ROBUTI(JO,163)=ROBSAR(IADOP+NCMLSQ) ! land/sea mask !not NGTHRB
!       ROBUTI(JO,165)=ROBSAR(IADOP+NCMSKT) ! skin temperature
!       ROBUTI(JO,168)=ROBUTI(JO,165)            ! temporary solution for T2m
!                                              ! take NCM1DB2T later and check NCMSKT=NCM1DBST
        ROBUTI(JO,163)=SATPRED(JOBS,MDB_LSM) ! land/sea mask
        ROBUTI(JO,164)=SATPRED(JOBS,MDB_OROGRAPHY) ! land elevation
        ROBUTI(JO,165)=SATPRED(JOBS,MDB_SKINTEMP_AT_RADIANCE(1)) ! skin temperature
        ROBUTI(JO,168)=SATPRED(JOBS,MDB_T2M) ! T2m

!       IOCH=INT(ROBSAR(IADO+NCMOCH))
!       ITPM=KBITLU(IOCH,1,10)
!       IF ( ITPM == NGTHR2) THEN
!          ISCAN = INT(ROBSAR(IADOP+NCMSLC))
!          IBOX=MOD(ISCAN,1000)/10
!          IMINI=MOD(ISCAN,10)
!          ROBUTI(JO,12+6) = 3*(MOD(IBOX-1,6))+MOD(IMINI-1,3)+1
!       IF ((IBOX < 1).OR.(IBOX > 30)) ROBUTI(JO,12+6) = -999
!       IF ((IMINI < 1).OR.(IMINI > 6)) ROBUTI(JO,12+6) = -999
!          IS=ROBUTI(JO,12+6)
!       IF ((IS < 1).OR.(IS > 18)) ROBUTI(JO,12+6) = -999
!       ELSE IF ( ITPM == NGTHR1) THEN
!         ISCAN = INT(ROBSAR(IADOP+NCMSLC))
!         ISCAN=MOD(ISCAN,100)
!         IF ((ISCAN > 56) .OR. (ISCAN < 1)) THEN
!          ROBUTI(JO,12+6) = -999
!         ELSE
!          ISCAN = MAX(2,ISCAN)
!          ISCAN = MIN(55,ISCAN)
!          ROBUTI(JO,12+6) = 1 + (ISCAN -2)/3
!         ENDIF
!        ELSE IF ( ITPM == NGTHRB) THEN
!*AF fov@atovs moved to scanpos@radiance
            ISCAN = INT(SATHDR(JOBS,MDB_SCANPOS_AT_RADIANCE))        ! should be NCMFOVA
            ROBUTI(JO,12+6) = ISCAN
!        ENDIF


! lecture directe des predicteurs
!       IPOS=NCM11DL+NBNIMOD*NBVALMOD
!       DO J=1,JP_NBPRED
!         PTOVS_NEW(JO)%PREDE(J)=ROBSAR(IADOP-1+IPOS+8+J)
!       ENDDO

!       Get predictors
!       DO I=1,KSECX
!         ROBUTI(JO,600+I-1)=ROBSAR(IADO+42+17+I)
!       ENDDO

        ROBUTI(JO,600)=SATPRED(JOBS,MDB_LSM)  ! land/sea mask
        ROBUTI(JO,601)=SATPRED(JOBS,MDB_OROGRAPHY)  ! orog
        ROBUTI(JO,602)=SATPRED(JOBS,MDB_SKINTEMP_AT_RADIANCE(1))  ! first guess surface T
        ROBUTI(JO,603)=SATPRED(JOBS,MDB_SNOW_DEPTH)
        ROBUTI(JO,604)=SATPRED(JOBS,MDB_SURFACE_CLASS)
        ROBUTI(JO,605)=SATPRED(JOBS,MDB_T2M)  ! 2m T
        ROBUTI(JO,606)=SATPRED(JOBS,MDB_ALBEDO) ! albedo
        ROBUTI(JO,607)=SATPRED(JOBS,MDB_WINDSPEED10M)  ! surface wind speed
        ROBUTI(JO,612)=SATPRED(JOBS,MDB_SKINTEMPER_AT_RADIANCE) !
!*AF 25/10/2010 I am not sure what is needed here; check with MF
        ROBUTI(JO,613)=SATPRED(JOBS,MDB_SKINTEMP_AT_RADIANCE(1)) ! after minimisation surface T ???
        ROBUTI(JO,614)=SATPRED(JOBS,MDB_CLDPTOP3_AT_RADIANCE) ! pred5
        ROBUTI(JO,615)=SATPRED(JOBS,MDB_CLDNE3_AT_RADIANCE) ! pred6

!         ATOVS                                 SSMI
!         +++++                                 ++++
! pred1   1000-300 hPa thickness                surface pressure
! pred2    300- 50 hPa thickness                surface temperature
! pred3   surface temperature                   total column water vapour
! pred4   total column water vapour             surface wind speed

! boucle sur le nb de wagons
!       INBW=INT(ROBSAR(IADO+NCMNLV))    ! nb wagon de l'obs
!       IHLN=INT(ROBSAR(IADO+NCMHLN))    ! longueur loco
!       IBLN=INT(ROBSAR(IADO+NCMBLN))    ! longueur wagon

        lecwagon : DO JW=MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
          IVNM=INT(ROBODY(JW,MDBVNM))    ! type d'obs
          IF(IVNM == VARNO%RAWBT) THEN      ! type d'obs
            IC=INT(ROBODY(JW,MDBPPP))    ! channel number
            IF(IC /= 0) THEN
              ROBUTI(JO,200+IC-1)=ROBODY(JW,MDBVAR)                     ! observed Tb
              ROBUTI(JO,300+IC-1)=ROBODY(JW,MDBTORBA)                   ! bias
!             ROBUTI(JO,400+IC-1)=ROBODY(JW,MDBOMF)+ROBODY(JW,MDBTORBA) ! obs-guess raw difference
!             ROBUTI(JO,500+IC-1)=ROBODY(JW,MDBOMN)+ROBODY(JW,MDBTORBA) ! obs-analysis raw difference
!!!!
! Mohamed did not remove the a priori bias as it is done later ... to be checked in other routines
!!!!
              ROBUTI(JO,400+IC-1)=ROBODY(JW,MDBOMF) ! obs-guess raw difference
              ROBUTI(JO,500+IC-1)=ROBODY(JW,MDBOMN) ! obs-analysis raw difference
            ENDIF
          ENDIF
        ENDDO lecwagon

      ENDDO lecobs
      NBTOVS=JO
      IF (NBTOVS /= 0) WRITE(6,*) NBTOVS,' DATA WITH SATID  ',KNUMSAT,' AND SENSOR ',KSENSOR


!------------------ FORMATS et ERREURS -------------------------------

!  - 4 -  Formats

 9001 FORMAT(7X,'Warning-',I3,' : pas de donnees TOVS ')
 9002 FORMAT(7X,'ERR : Incoherence sur nb messages ')

!  - 5 -  Erreurs

 900  CONTINUE

      IF (KCRD.EQ.1) WRITE(NULOUT,9001) KNUMSAT
      IF (KCRD.EQ.2) WRITE(NULOUT,9002)
      IF (LHOOK) CALL DR_HOOK('EXTR_LEC_1C',1,ZHOOK_HANDLE)

      RETURN

#include "openmp_obs_undef.h"

      END SUBROUTINE EXTR_LEC_1C
