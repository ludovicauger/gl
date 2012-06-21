      SUBROUTINE SUERCOOB

!**** SUBROUTINE SUERCOOB - SET-UP OBSERVATION ERROR CORRELATION

!          D. VASILJEVIC     ECMWF          24/1/1990

!*    METHOD
!     ------
!        READ COEFFICIENTS FROM A FILE AND DEFINE OBS. CORRELATION INFO. TABLE

!*    EXTERNALS
!     ---------
!        SUERCOOB IS CALLED BY SUBROUTINE SUOBS

!     Modifications:
!        F. Bouttier   28-05-96 : Clean NSTAMO option, remove namelist NAMEROB.

!     ------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXOTP
      USE YOMLUN   , ONLY : NULTMP
      USE YOMCOCTP , ONLY : NTEMP
      USE YOMEROB  , ONLY : NRZPAR   ,NFCOMA   ,RCZR     ,RCXR     ,
     &            RCZRCOR  ,NRZVAR   ,NMXXENT  ,NMXYENT  ,NWINDE   ,
     &            NUENTR   ,NVENTR   ,NMASHE   ,NTENTR   ,NHENTR   ,
     &            NZENTR   ,NCLOUE   ,NCLWENTR ,NCCENTR  ,NPRESE   ,
     &            NPSENTR  ,NSPEHE   ,NQENTR   ,NDUM     ,NNLONS   ,
     &            NZA1     ,NZA2

      IMPLICIT LOGICAL(L)
      INTEGER IDUM(NDUM),INLONS(NNLONS)
      REAL    ZA(NZA1,NZA2)
!     ------------------------------------------------------------------

!         1.      GET COEFFICIENTS FOR OBS. ERROR CORRELATION
!                 -------------------------------------------

!       Read file informations (DDR)
      OPEN(UNIT=NULTMP,ACTION='READ',STATUS='OLD',FILE='rszcoef_fmt')
      READ(NULTMP,'(I5)') NRZVAR
      READ(NULTMP,'(10I5)')(NRZPAR(J),J=1,NRZVAR) 

!       Read the coefficients
      DO JVAR=1,NRZVAR
        READ(NULTMP,'(3E25.15)') (ZA(J,JVAR),J=1,NRZPAR(JVAR))
      ENDDO

!       Store them into appropriate arrays
      RCZR   (1:NRZPAR(1)) = ZA(1:NRZPAR(1),1)
      RCXR   (1:NRZPAR(2)) = ZA(1:NRZPAR(2),2)
      RCZRCOR(1:NRZPAR(3)) = ZA(1:NRZPAR(3),3)

      CLOSE(NULTMP)
!     ------------------------------------------------------------------

!         2. DEFINE CORRELATION INFO. TABLE
!            ------------------------------

!*          2.0   Define size/entries in the table

      NWINDE  = 2
      NUENTR  = 1
      NVENTR  = 2

      NMASHE  = 3
      NTENTR  = 3
      NHENTR  = 4
      NZENTR  = 5

      NCLOUE  = 2
      NCCENTR = 6
      NCLWENTR= 7

      NPRESE  = 1
      NPSENTR = 8

      NSPEHE  = 1
      NQENTR  = 9

!*          2.1   Preset it to 0

      NFCOMA(1:NMXYENT,1:NMXXENT,1:NMXOTP) = 0

!*          2.2   Specify correlations for each obs type

!     There is currently no obs correlation for all non-TEMP observations

!*             2.2.1 TEMP correlation is :  <T,T> , <RH,RH> , <Z,Z>

      NFCOMA(NTENTR,NTENTR,NTEMP) = 1
      NFCOMA(NHENTR,NHENTR,NTEMP) = 1
      NFCOMA(NZENTR,NZENTR,NTEMP) = 1

      RETURN
      END SUBROUTINE SUERCOOB
