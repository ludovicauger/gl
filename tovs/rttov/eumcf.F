      SUBROUTINE EUMCF(KERR,MSAT,KIDSAT,KNSAT,IVCH)
C
C**** *EUMCF* - INITIALISE SATELLITE-DEPENDENT DATA FOR METEOSAT.
C
C     PURPOSE.
C     --------
C          TO INITIALISE SATELLITE-DEPENDENT DATA AND COEFFICIENTS
C          FOR RTTOV ROUTINES FOR ALL METEOSAT SATELLITES.
C
C**   INTERFACE.
C     ----------
C          *CALL* *EUMCF(KERR,MSAT,KIDSAT,KNSAT)*
C               *KERR*  -  ERROR FLAG, RETURNS *KERR.NE.*0 IF ERROR.
C               *MSAT*   - SATELLITE INDEX OF COEF ARRAY
C               *KIDSAT* - INPUT ARRAY OF SATELLITES TO BE PROCESSED
C                          METEOSAT-5=5,METEOSAT-6=6 etc
C               *KNSAT* -  NUMBER OF SATELLITES TO BE PROCESSED (max of 2)
C          PUTS OUTPUT IN *COMMON*S * /PRFREF/,/TAUCFN/,/TOVCHN/,*
C
C     EXTERNALS.
C     ----------
C          NONE.
C
C     AUTHOR.
C     -------
C       R.W.SAUNDERS       *ECMWF*        11/7/96.
C
C     MODIFICATIONS.
C     --------------
C     Rose Munro (Dec 97) MSAT changed to be an input parameter
C     Roger Saunders (Apr 98) modified for 43 levels
C     Roger Saunders (Nov 98) updated for IEEE
C
      USE DISTIO , ONLY : MRFSFILE
      USE YOMLUN , ONLY : NULOUT

      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "cparam.h"
#include "taucfn.h"
#include "tovchn.h"
#include "msufrq.h"
#include "prfref.h"
#include "prfcon.h"
#include "prflim.h"
#include "geocon.h"
C
      CHARACTER*6 head1
      CHARACTER*7 head2
      CHARACTER*1 header
      CHARACTER*5 header1
      CHARACTER*7 header2
      CHARACTER*6 header3
      CHARACTER*7 header4
      CHARACTER*40 header5

           CHARACTER(LEN=255) :: filename

           INTEGER MSAT,INSAT
           INTEGER :: IVCH(JPCH,JPNSAT)           
           INTEGER STATUS(27,JPNSAT)
           INTEGER SATID,IFOUND
           REAL ZHBUF(506),ZMBUF(732),ZSSUWV(3)
           INTEGER KIDSAT(KNSAT)
           REAL ZHTSAT(JPNSAT)                ! SAT HEIGHT
           LOGICAL LLGET
           DATA REARTH/6371.03/               ! RADIUS OF EARTH
           DATA IPCH/2/
C .....IPCH IS 2 BECAUSE FILES HAVE RECORDS ONLY FOR CHANS 1-2
C ....change this for MSG
************************************************************************************
*1. READ TRANSMISSION COEFFICIENTS,GAMMAS,WAVENUMBERS                                *
************************************************************************************

      INSAT = MSAT
      IFOUND = 0
      ILEV = JPLEV

      STATUS(:,:) = 0

      IF (KNSAT.GT.JPMET) THEN
           WRITE(NULOUT,*)'EUMCF: too many METEOSAT sat ids '
           KERR=2
           RETURN
      ENDIF
      
      IF (IPCH.GT.JPHIR)KERR=3   ! CANNOT HAVE MORE THAN HIRS
      IF(KERR.NE.0)RETURN
            
      DO 5 JSAT = 1 , KNSAT
      IF ((KIDSAT(JSAT) - 4).LT.1.OR.(KIDSAT(JSAT) - 4).GT.JPMET) THEN
           KERR=9
           WRITE(NULOUT,*)'EUMCF: METEOSAT satid problem'
           RETURN
      ENDIF
 5    CONTINUE      

      CALL MRFSFILE('rt_ieee_meteosat.dat', filename)
      INQUIRE(FILE=trim(filename),EXIST=LLIEEE)

      IF(LLIEEE) THEN
        WRITE(NULOUT,*) 'EUMCF now reading ieee-file'
        OPEN(IU1,STATUS='OLD',ACCESS='SEQUENTIAL',FORM='UNFORMATTED',
     *  FILE=trim(filename),ERR=999)
      ELSE
        CALL MRFSFILE('rt_coef_meteosat.dat', filename)
        WRITE(NULOUT,*) 'EUMCF now reading ascii-file'
        OPEN(IU1,STATUS='OLD',ACCESS='SEQUENTIAL',FORM='FORMATTED',
     *  FILE=trim(filename),ERR=999)
      ENDIF
C     
C...now skip over early satellite records not interested in
      DO JSAT=1,JPMET
      IF ( IFOUND .LT. KNSAT)THEN
        IF(LLIEEE) THEN
          READ(IU1) SATID,IJPCH,IILEV
          IF(IJPCH.GT.IPCH .OR. IILEV.NE.ILEV) THEN
            KERR = 11
            RETURN
          ENDIF
        ELSE
          READ(IU1,104) head1,SATID,head2
        ENDIF
C
        IF(SATID.LE.4 .OR. SATID.GT.(JPMET+4))THEN
          KERR = 9
          RETURN
        ENDIF
C
C..is this a satellite we want?
        LLGET = .FALSE.
        DO JJSAT = 1 , KNSAT 
          IF (SATID .EQ. KIDSAT(JJSAT))THEN
            LLGET  = .TRUE.
            MSAT   = INSAT + JJSAT
            IFOUND = IFOUND + 1
          ENDIF
        ENDDO
C
        IF(LLIEEE) THEN
          IF(LLGET) THEN
            READ(IU1) ZPEEDL,ZPCON1,ZPCON2,ZHTSAT(MSAT),NBIAS,NRTTOV
            READ(IU1) M,STATUS(:,MSAT),WVNUM(:,MSAT)
     &               ,TC1(:,MSAT),TC2(:,MSAT),GAMMA(:,MSAT)
            READ(IU1) PREF(:,MSAT),TREF(:,MSAT),WREF(:,MSAT),
     &      TOZREF(:,MSAT),OZREF(:,MSAT)
            WREF(I,MSAT) = WREF(I,MSAT)*1000.  ! Kg/kg to g/kg
            OZREF(I,MSAT) = OZREF(I,MSAT)*RCNV !kg/kg-->ppmv               
            READ(IU1)TMAX(:,MSAT),TMIN(:,MSAT),QMAX(:,MSAT),
     &       QMIN(:,MSAT),OZMAX(:,MSAT),OZMIN(:,MSAT) 
            READ(IU1) (CFM(:,:,MSAT,JI),JI=1,JPCOFM)
            READ(IU1) (CFW(:,:,MSAT,JI),JI=1,JPCOFW)
            READ(IU1) (CFO(:,:,MSAT,JI),JI=1,JPCOFO)
          ELSE
            READ(IU1)
            READ(IU1)
            READ(IU1)
            READ(IU1)
            READ(IU1)
            READ(IU1)
            READ(IU1)
          ENDIF
        ELSE
          READ(IU1,105)header,NUMHD,NUMDT,header1,NBIAS,header2,
     &    NRTTOV,HEADER3,IILEV,HEADER4,IJPCH,HEADER5
          IF(IJPCH.NE.IPCH .OR. IILEV.NE.ILEV) THEN
            KERR = 11
            RETURN
          ENDIF
C     
          DO I=1,NUMHD
            READ(IU1,*)
          ENDDO
          IF(LLGET) THEN
            READ(IU1,215) ZPEEDL,ZPCON1,ZPCON2,ZHTSAT(MSAT)
          ELSE
            READ(IU1,*)
          ENDIF  
          READ(IU1,*)
          READ(IU1,*)
C
          DO JCH=1,IJPCH
            IF(LLGET) THEN
              READ(IU1,415)M,STATUS(JCH,MSAT),WVNUM(JCH,MSAT),
     S                     TC1(JCH,MSAT),TC2(JCH,MSAT),GAMMA(JCH,MSAT)
            ELSE
              READ(IU1,*)
            ENDIF
          ENDDO
C....Read reference profile........................
          READ(IU1,*)
          DO I=1,ILEV
            IF(LLGET) THEN
              READ(IU1,515)PREF(I,MSAT),TREF(I,MSAT),
     &                     WREF(I,MSAT),TOZREF(I,MSAT),OZREF(I,MSAT)
               WREF(I,MSAT) = WREF(I,MSAT)*1000.  ! Kg/kg to g/kg
               OZREF(I,MSAT) = OZREF(I,MSAT)*RCNV !kg/kg-->ppmv               
            ELSE
              READ(IU1,*)
            ENDIF
          ENDDO
C....Now read RT limits ............................
          READ(IU1,*)
          DO I = 1 , ILEV  
            IF(LLGET) THEN
              READ(IU1,915)PP,TMAX(I,MSAT),TMIN(I,MSAT),
     &  QMAX(I,MSAT),QMIN(I,MSAT),OZMAX(I,MSAT),OZMIN(I,MSAT) 
            ELSE
              READ(IU1,*)
            ENDIF
          ENDDO
C...Now read coefficients............
          READ(IU1,*)
          DO JK=1,IJPCH
            DO JJ=1,ILEV
              IF(LLGET) THEN
                READ(IU1,615)(CFM(JJ,JK,MSAT,JI),JI=1,5)
                READ(IU1,615)(CFM(JJ,JK,MSAT,JI),JI=6,JPCOFM)
              ELSE
                READ(IU1,*)
                READ(IU1,*)
              ENDIF
            ENDDO
          ENDDO
C
          READ(IU1,*)
          DO JK=1,IJPCH
            DO JJ=1,ILEV
              IF(LLGET) THEN
                READ(IU1,615)(CFW(JJ,JK,MSAT,JI),JI=1,5)
                READ(IU1,615)(CFW(JJ,JK,MSAT,JI),JI=6,JPCOFW)
              ELSE
                READ(IU1,*)
                READ(IU1,*)
              ENDIF
            ENDDO
          ENDDO
C
          READ(IU1,*)
          DO JK=1,IJPCH
            DO JJ=1,ILEV
              IF(LLGET) THEN
                READ(IU1,615)(CFO(JJ,JK,MSAT,JI),JI=1,5)
                READ(IU1,615)(CFO(JJ,JK,MSAT,JI),JI=6,JPCOFO)
              ELSE
                READ(IU1,*)
                READ(IU1,*)
              ENDIF
            ENDDO
          ENDDO
        ENDIF
C
      ENDIF
      ENDDO
C
105   format(A1,I1,1X,I4,1X,A5,I2,A7,I1,A6,I2,A7,I2,A40)
215   format(F13.1,1x,E13.7,1x,F8.6,1x,E10.2)
104   FORMAT(A6,I2,5x,A7)
315   FORMAT(f10.8,1x,f10.8,1x,f10.8,1x,f10.8)
415   FORMAT(I2,1x,I1,1x,E18.10,1x,E18.10,1x,E18.10,1x,E18.10)
515   FORMAT(F7.2,1X,F7.3,1X,E12.6,1X,F7.3,1X,E12.6) 
615   FORMAT(5(1x,E15.8))
915   FORMAT(3(1X,F7.2),4(1X,E10.4)) 
C
CC***********************************************************************************
C*  2.  Compute all METEOSAT specific constants                                                                               *
C***********************************************************************************
 400  CONTINUE
C 
      DO 420 JSAT = INSAT + 1 , INSAT + KNSAT
C
C*         2.1  STORE  PLANCK FUNCTION COEFFICIENTS + VALID CHAN IDS.
C
      MCHUS = 0
      DO 410 JCH=1,IJPCH
           BCON1(JCH,JSAT)=ZPCON1*WVNUM(JCH,JSAT)**3
           BCON2(JCH,JSAT)=ZPCON2*WVNUM(JCH,JSAT)
           IF(STATUS(JCH,JSAT).EQ.1)THEN
                MCHUS = MCHUS + 1
                IVCH(MCHUS,JSAT)=JCH
           ENDIF
 410  CONTINUE
C
C     -----------------------------------------------------------------
C
C*        2.2  SET UP SATELLITE GEOMETRY CONSTANTS
C              --- -- --------- -------- ----------
           HTSAT(JSAT)=ZHTSAT(JSAT)          ! SATELLITE HEIGHT
           RATOE(JSAT)=(REARTH+HTSAT(JSAT))/REARTH
 420  CONTINUE         
C
C     -----------------------------------------------------------------
C
      CLOSE(IU1)
      MSAT = INSAT + IFOUND
      RETURN

 999  CALL ABOR1(' TOVSCODE: METEOSAT RT FILE OPEN PROBLEM')     
C      
      MSAT = INSAT + IFOUND
      RETURN
      END
