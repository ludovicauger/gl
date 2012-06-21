      SUBROUTINE TOVCF(KERR,MSAT,KIDSAT,KNSAT,IVCH)
C
C**** *TOVCF* - INITIALISE SATELLITE-DEPENDENT DATA FOR TOVS.
C
C     PURPOSE.
C     --------
C          TO INITIALISE SATELLITE-DEPENDENT DATA AND COEFFICIENTS
C          FOR TOVS RT ROUTINES FOR ALL NOAA SATELLITES.
C
C**   INTERFACE.
C     ----------
C          *CALL* *TOVCF(KERR,MSAT,KIDSAT,KNSAT,IVCH)*
C               *KERR*  -  ERROR FLAG, RETURNS *KERR.NE.*0 IF ERROR.
C               *MSAT*  -  SATELLITE INDEX
C               *KIDSAT* - INPUT ARRAY OF SATELLITES TO BE PROCESSED
C                          NOAA-2=1,NOAA-5=4,TIROS-N=5, NOAA-6=6, NOAA-7=7, ETC
C               *KNSAT* -  NUMBER OF SATELLITES TO BE PROCESSED (MAX OF 3)
C               *IVCH*  -  LIST OF VALID CHANNELS
C          PUTS OUTPUT IN *COMMON*S * /PRFREF/,/TAUCFN/,/TOVCHN/,*
C          * /MSUFRQ/ *.
C
C     EXTERNALS.
C     ----------
C          NONE.
C
C     REFERENCE.
C     ----------
C          ECMWF TECH MEM 176.
C
C     AUTHOR.
C     -------
C          J.R.EYRE/R.SAUNDERS       *ECMWF*        10/12/90.
C
C     MODIFICATIONS.
C     --------------
C          18/09/91  CHANGED COEFF FILES FOR NOAA-12
C          13/08/92. FOR VERSION 2. STORE FOR REQUIRED SATS ONLY
C                    ADD SSU AND CHANGE CHANNEL INDICES TO:
C                    1-20 = HIRS 1-20, 21-24 = MSU 1-4, 25-27 = SSU 1-3
C Modified by Marco Matricardi,ECMWF,18/3/95 to read sequential
C formatted input files*
C  11/7/96   MODIFIED TO READ FILE FASTER ON VPP AND ALSO SAT HEIGHT
C Modified by Erik Andersson to read either ASCII or IEEE input file
C Modified by Roger Saunders to add bias file version in arg list
C Modified to include ozone 19/6/97
C Modified by Rose Munro (Dec 97) to add MSAT as an input parameter
C Modified by Roger SAunders (May 98) for 43 lev code + ATOVS + satzen
C Modified by Roger SAunders (Mar 99) to allow for (NOAA-2->NOAA-5)
C Note for VTPR filter sets 1 and 3 are loaded up for all 4 sats
C so there are 16 channels
C***********************************************************************
C
      USE DISTIO , ONLY : MRFSFILE 
      USE YOMLUN , ONLY : NULOUT

      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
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
#include "emismw.h"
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

      INTEGER MSAT,INSAT,ICH(JPNSAT)
      INTEGER STATUS(JPCH,JPNSAT)
      INTEGER SATID,IFOUND
C
      INTEGER KIDSAT(JPTOVS),IKSAT(JPTOVS)
      INTEGER :: IVCH(JPCH,JPNSAT)
      REAL ZHTSAT(JPNSAT)                ! SAT HEIGHT
      DATA REARTH/6371.03/               ! RADIUS OF EARTH
C
C************************************************************************************
C  1.  READ TRANSMISSION COEFFICIENTS,GAMMAS,WAVENUMBERS   ETC                             *
C************************************************************************************
C
      BCON1(:,:)=1.
      BCON2(:,:)=1.
      INSAT = MSAT
      ILEV = JPLEV
      IFOUND = 0
      LERA40=.FALSE.
      MPOL(:,:) = 0
      IF(KNSAT.GT.3)THEN
        WRITE(NULOUT,*) 'TOVCF:too many TOVS sats requested max of 3' 
        KERR=2
        RETURN
      ENDIF
C
      CALL MRFSFILE('rt_coef_ieee.dat', filename)
      INQUIRE(FILE=trim(filename),EXIST=LLIEEE)

      IF(LLIEEE) THEN
        WRITE(NULOUT,*) 'TOVCF now reading ieee-file'
        OPEN(IU1,STATUS='OLD',ACCESS='SEQUENTIAL',
     &  FORM='UNFORMATTED',FILE=trim(filename),ERR=999)
        READ(IU1) SATID,IJPCH,IILEV
        IF(IJPCH.EQ.JPVTPR)LERA40=.TRUE.
        REWIND(IU1)
      ELSE
        CALL MRFSFILE('rt_coef_fmt.dat', filename)
        WRITE(NULOUT,*) 'TOVCF now reading ascii-file'
        OPEN(IU1,STATUS='OLD',ACCESS='SEQUENTIAL',
     &  FORM='FORMATTED',FILE=trim(filename),ERR=999)
        READ(IU1,104) head1,SATID,head2
        READ(IU1,105)header,NUMHD,NUMDT,header1,NBIAS,header2,
     &  NRTTOV,HEADER3,IILEV,HEADER4,IJPCH,HEADER5
        IF(IJPCH.EQ.JPVTPR)LERA40=.TRUE.
        REWIND(IU1)
      ENDIF
C
C..put required sat ids in array 
      DO JJSAT=1,KNSAT
        IF(LERA40)THEN
          IKSAT(JJSAT)=KIDSAT(JJSAT)      ! Allow for VTPR
        ELSE      
          IKSAT(JJSAT)=KIDSAT(JJSAT)-4     
        ENDIF
        IF (IKSAT(JJSAT).LT.1.OR.IKSAT(JJSAT).GT.JPTOVS) THEN
          KERR=9
          RETURN
        ENDIF
      ENDDO
C
      DO JSAT=1,JPTOVS
      IF(IFOUND.LT.KNSAT)THEN           ! Only read if want more sats
C
        IF(LLIEEE) THEN
          READ(IU1) SATID,IJPCH,IILEV
          IF(IJPCH.GT.JPCH .OR. IILEV.NE.ILEV) THEN
            WRITE(NULOUT,*) 'TOVCF:Too many chans or levels differ' 
            KERR = 11
            RETURN
          ENDIF
        ELSE
          READ(IU1,104) head1,SATID,head2
        ENDIF
C
        IF(SATID.LE.0 .OR. SATID.GT.JPTOVS)THEN
          KERR = 9
          WRITE(NULOUT,*) 'TOVCF:bad satid ' 
          RETURN
        ENDIF
C
C..is this a satellite we want?
        LLGET = .FALSE.
        DO JJSAT = 1 , KNSAT 
          IF (SATID .EQ. IKSAT(JJSAT))THEN
            LLGET = .TRUE.
            MSAT = JJSAT
            IFOUND = IFOUND + 1
            ICH(MSAT) = JPHIR+JPMSU+JPSSU               ! TOVS satellite
            IF(LERA40 .AND. SATID.LE.4)ICH(MSAT)=JPVTPR ! VTPR satellite
            IF((LERA40.AND.SATID.GT.14) .OR.
     &      (.NOT.LERA40.AND.SATID.GT.10))ICH(MSAT)=47   ! ATOVS
            IF(ICH(MSAT).GT.JPCH)THEN
              KERR = 3
              RETURN
            ENDIF
          ENDIF
        ENDDO
C
        IF(LLIEEE) THEN
          IF(LLGET) THEN
            IF(IJPCH.NE.ICH(MSAT)) THEN
              KERR = 11
              RETURN
            ENDIF
            READ(IU1) ZPEEDL,ZPCON1,ZPCON2,ZHTSAT(MSAT),NBIAS,NRTTOV
            READ(IU1) M,STATUS(:,MSAT),WVNUM(:,MSAT)
     &               ,TC1(:,MSAT),TC2(:,MSAT),GAMMA(:,MSAT)
            READ(IU1) EMC(:),MPOL(:,MSAT)
            READ(IU1) PREF(:,MSAT),TREF(:,MSAT),WREF(:,MSAT),
     &      TOZREF(:,MSAT),OZREF(:,MSAT)
            WREF(:,MSAT) = WREF(:,MSAT)*1000.  ! Kg/kg to g/kg
            OZREF(:,MSAT) = OZREF(:,MSAT)*RCNV !kg/kg-->ppmv               
C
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
            READ(IU1)
          ENDIF
        ELSE
          READ(IU1,105)header,NUMHD,NUMDT,header1,NBIAS,header2,
     &    NRTTOV,HEADER3,IILEV,HEADER4,IJPCH,HEADER5
          IF(LLGET)THEN
           IF(IJPCH.NE.ICH(MSAT) .OR. IILEV.NE.ILEV) THEN
            KERR = 11
            RETURN
           ENDIF
          ENDIF
C     
          DO I=1,NUMHD
            READ(IU1,*)
          ENDDO
          IF(LLGET) THEN
            READ(IU1,*) ZPEEDL,ZPCON1,ZPCON2,ZHTSAT(MSAT)
	    write(0,*) 'sat ',MSAT,ZPEEDL,ZPCON1,ZPCON2,ZHTSAT(MSAT)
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
C          
          DO IREC=1,4
              READ(IU1,*)
          ENDDO
C....Read microwave surface emissivity model coeffs...
          IF(LLGET) THEN
            DO IREC=1,15
              IF(IREC.LT.15)THEN
               READ(IU1,*)(EMC((IREC-1)*4+I),I=1,4)
              ELSE
               READ(IU1,*)(EMC((IREC-1)*4+I),I=1,3)
              ENDIF
            ENDDO
            READ(IU1,*)
            IF((LERA40.AND.SATID.LE.14).OR.
     &      (.NOT.LERA40 .AND. SATID.LE.10))THEN
              READ(IU1,*)(MPOL(20+I,MSAT),I=1,JPMSU)
            ELSE
              READ(IU1,*)(MPOL(27+I,MSAT),I=1,JPAMSU)
            ENDIF
          ELSE
              DO IREC = 1 , 17
                READ(IU1,*)
              ENDDO
          ENDIF
          READ(IU1,*)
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
C...Now read transmittance coefficients............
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
          IF(LERA40.AND.SATID.LE.4)THEN
            IJPCHOZ = JPVTPR
          ELSE
            IJPCHOZ = JPHIR
          ENDIF
          DO JK=1,IJPCHOZ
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
215   format(F13.1,1x,E13.7,1x,F8.6,1x,F5.1)
104   FORMAT(A6,I2,5x,A7)
315   FORMAT(f10.8,1x,f10.8,1x,f10.8,1x,f10.8)
415   FORMAT(I2,1x,I1,1x,E18.10,1x,E18.10,1x,E18.10,1x,E18.10)
515   FORMAT(F7.2,1X,F7.3,1X,E12.6,1X,F7.3,1X,E12.6) 
615   FORMAT(5(1x,E15.8))
915   FORMAT(3(1X,F7.2),4(1X,E10.4)) 
C
C
      DO 405 JJJ=1,JPCH
      DO 406 JJK=1,JPNSAT
	IF(TC2(JJJ,JJK).EQ.0) TC2(JJJ,JJK)=1.0
 406  CONTINUE
 405  CONTINUE
C*****************************************************************************
C*     COMPUTE ALL TOVS SPECIFIC CONSTANTS/COEFFS   
C*****************************************************************************                                                                         *
C     -----------------------------------------------------------------
C
C*         2.  STORE PLANCK FUNCTION COEFFICIENTS + VALID CHANNEL IDS.
C
      DO 430 JSAT=INSAT + 1, INSAT + KNSAT
      MCHUS = 0
      DO 410 JCH=1,ICH(JSAT)
	   IF(WVNUM(JCH,JSAT)==0.) WVNUM(JCH,JSAT)=1.
           BCON1(JCH,JSAT)=ZPCON1*WVNUM(JCH,JSAT)**3
           BCON2(JCH,JSAT)=ZPCON2*WVNUM(JCH,JSAT)
           IF(STATUS(JCH,JSAT).EQ.1)THEN
                MCHUS = MCHUS + 1
                IVCH(MCHUS,JSAT)=JCH
           ENDIF
 410  CONTINUE
 430  CONTINUE
C
C     -----------------------------------------------------------------
C
C*         3.  STORE FREQUENCIES IN GHZ
C
      DO 540 JSAT=INSAT + 1,INSAT + KNSAT
      DO 510 JCH=1,ICH(JSAT)
           FREQ(JCH,JSAT)=WVNUM(JCH,JSAT)*ZPEEDL/1.0E9
 510  CONTINUE
 540  CONTINUE
C
C*         4.  SET UP SATELLITE GEOMETRY CONSTANTS
C              --- -- --------- -------- ----------
      DO 610 JSAT=INSAT + 1,INSAT + KNSAT
           HTSAT(JSAT)=ZHTSAT(JSAT)          ! SATELLITE HEIGHT
           RATOE(JSAT)=(REARTH+HTSAT(JSAT))/REARTH
 610  CONTINUE
C
C     -----------------------------------------------------------------
C
      CLOSE(IU1)
      MSAT = INSAT + IFOUND
      RETURN

 999  CALL ABOR1(' TOVSCODE: NOAA RT FILE OPEN PROBLEM')     
C
      RETURN
      END
