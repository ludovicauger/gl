      SUBROUTINE TOVCF(KERR,MSAT,KIDSAT,KNSAT)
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
C          *CALL* *TOVCF(KERR,KIDSAT,KNSAT)*
C               *KERR*  -  ERROR FLAG, RETURNS *KERR.NE.*0 IF ERROR.
C               *KIDSAT* - INPUT ARRAY OF SATELLITES TO BE PROCESSED
C                          TIROS-N=5, NOAA-6=6, NOAA-7=7, ETC
C               *KNSAT* -  NUMBER OF SATELLITES TO BE PROCESSED (MAX OF 3)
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
C          J.R.EYRE       *ECMWF*        10/12/90.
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
C Modified by Rose Munro (Dec 97) to add MSAT as an input parameter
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
#include "geocon.h"
#include "emisir.h"
C
      CHARACTER*6 head1
      CHARACTER*7 head2
      CHARACTER*1 header
      CHARACTER*78 header1

      CHARACTER(LEN=255) :: filename

      INTEGER MSAT,INSAT
      INTEGER STATUS(27,JPNSAT)
      INTEGER SATID
C
      INTEGER KIDSAT(*),IKSAT(JPTOVS)
      REAL ZHTSAT(JPNSAT)                ! SAT HEIGHT
      DATA REARTH/6371.03/               ! RADIUS OF EARTH
      DATA ICH/27/,ICOFM/14/,ICOFW/14/,ICOFO/4/,ILEV/40/
      DATA IHIR/19/,IMSU/4/,ISSU/3/

C  IHIR IS 19 BECAUSE FILES HAVE RECORDS ONLY FOR CHANS 1-19
************************************************************************************
*  1.  READ TRANSMISSION COEFFICIENTS,GAMMAS,WAVENUMBERS   ETC                             *
************************************************************************************

      INSAT = MSAT
      IF(KNSAT.GT.JPTOVS)THEN
        WRITE(NULOUT,*) 'TOVCF: too many TOVS sat ids' 
        KERR=2
        RETURN
      ENDIF
      IF(ICH.NE.JPCH)       KERR=3
      IF(ILEV.NE.JPLEV)     KERR=4
      IF(ICOFM.NE.JPCOFM)   KERR=5
      IF(ICOFW.NE.JPCOFW)   KERR=6
      IF(IHIR.NE.JPHIR-1)   KERR=7
      IF(IMSU.NE.JPMSU)     KERR=8
      IF(ISSU.NE.JPSSU)     KERR=10
C
      IF(KERR.NE.0)         RETURN
C
      CALL MRFSFILE('rt_coef_ieee.dat', filename)
      INQUIRE(FILE=trim(filename),EXIST=LLIEEE)

      IF(LLIEEE) THEN
        WRITE(NULOUT,*) 'TOVCF now reading ieee-file'
        OPEN(IU1,STATUS='OLD',ACCESS='SEQUENTIAL',
     *  FORM='UNFORMATTED',FILE=trim(filename),ERR=999)
      ELSE
        CALL MRFSFILE('rt_coef_fmt.dat', filename)
        WRITE(NULOUT,*) 'TOVCF now reading ascii-file'
        OPEN(IU1,STATUS='OLD',ACCESS='SEQUENTIAL',
     *  FORM='FORMATTED',FILE=trim(filename),ERR=999)
      ENDIF
C
C..put required sat ids in array 
      DO JJSAT=1,KNSAT
        IKSAT(JJSAT)=KIDSAT(JJSAT)-4      
        IF (IKSAT(JJSAT).LT.1.OR.IKSAT(JJSAT).GT.JPTOVS) THEN
          KERR=9
          RETURN
        ENDIF
      ENDDO
C
      DO JSAT=1,JPTOVS
C
        IF(LLIEEE) THEN
          READ(IU1) SATID,IJPCH,IILEV
          IF(IJPCH.NE.JPCH .OR. IILEV.NE.ILEV) THEN
            KERR = 11
            RETURN
          ENDIF
        ELSE
          READ(IU1,104) head1,SATID,head2
        ENDIF
C
        IF(SATID.LE.0 .OR. SATID.GT.JPTOVS)THEN
          KERR = 9
          RETURN
        ENDIF
C
C..is this a satellite we want?
        LLGET = .FALSE.
        DO JJSAT = 1 , KNSAT 
          IF (SATID .EQ. IKSAT(JJSAT))THEN
            LLGET = .TRUE.
            MSAT = MSAT + 1
          ENDIF
        ENDDO
C
        IF(LLIEEE) THEN
          IF(LLGET) THEN
            READ(IU1) ZPEEDL,ZPCON1,ZPCON2,ZHTSAT(MSAT)
            READ(IU1) M,STATUS(:,MSAT),WVNUM(:,MSAT)
     S               ,TC1(:,MSAT),TC2(:,MSAT),GAMMA(:,MSAT)
            READ(IU1) PREF(:,MSAT),TREF(:,MSAT),
     &                WREF(:,MSAT),OZREF(:,MSAT)
            READ(IU1) (CFM(JI,:,:,MSAT),JI=1,10)
            READ(IU1) (CFW(JI,:,:,MSAT),JI=1,10)
            READ(IU1) (CFO(I,:,:,MSAT),I=1,4)
          ELSE
            READ(IU1)
            READ(IU1)
            READ(IU1)
            READ(IU1)
            READ(IU1)
            READ(IU1)
          ENDIF
        ELSE
          READ(IU1,105)header,NUMHD,NUMDT,header1
          DO I=1,NUMHD-1
            READ(IU1,*)
          ENDDO
          READ(IU1,*)
          IF(LLGET) THEN
            READ(IU1,215) ZPEEDL,ZPCON1,ZPCON2,ZHTSAT(MSAT)
            READ(IU1,*)
            READ(IU1,315) SEM1,SEM2,SEM3,SEM4
          ELSE
            READ(IU1,*)
            READ(IU1,*)
            READ(IU1,*)
          ENDIF  
          READ(IU1,*)
          READ(IU1,*)
C
          DO JCH=1,JPCH
            IF(LLGET) THEN
              READ(IU1,415)M,STATUS(JCH,MSAT),WVNUM(JCH,MSAT),
     S                     TC1(JCH,MSAT),TC2(JCH,MSAT),GAMMA(JCH,MSAT)
            ELSE
              READ(IU1,*)
            ENDIF
          ENDDO
C
          READ(IU1,*)
          DO I=1,ILEV
            IF(LLGET) THEN
              READ(IU1,515)PREF(I,MSAT),TREF(I,MSAT),
     &                     WREF(I,MSAT),OZREF(I,MSAT)
            ELSE
              READ(IU1,*)
            ENDIF
          ENDDO
C
          READ(IU1,*)
          DO JK=1,JPCH
            DO JJ=1,ILEV
              IF(LLGET) THEN
                READ(IU1,615)(CFM(JI,JJ,JK,MSAT),JI=1,5)
                READ(IU1,615)(CFM(JI,JJ,JK,MSAT),JI=6,10)
              ELSE
                READ(IU1,*)
                READ(IU1,*)
              ENDIF
            ENDDO
          ENDDO
C
          READ(IU1,*)
          DO JK=1,JPCH
            DO JJ=1,ILEV
              IF(LLGET) THEN
                READ(IU1,615)(CFW(JI,JJ,JK,MSAT),JI=1,5)
                READ(IU1,615)(CFW(JI,JJ,JK,MSAT),JI=6,10)
              ELSE
                READ(IU1,*)
                READ(IU1,*)
              ENDIF
            ENDDO
          ENDDO
C
          READ(IU1,*)
          DO J=1,JPCH
            DO JL=1,ILEV
              IF(LLGET) THEN
                READ(IU1,715)(CFO(I,JL,J,MSAT),I=1,4)
              ELSE
                READ(IU1,*)
              ENDIF
            ENDDO
          ENDDO
        ENDIF
C
      ENDDO
C
105   format(A1,I1,1X,I4,A73)
215   format(E10.4,1x,E10.4,1x,E10.4,1x,E10.2)
104   FORMAT(A6,I2,5x,A7)
315   FORMAT(f10.8,1x,f10.8,1x,f10.8,1x,f10.8)
415   FORMAT(I2,1x,I1,1x,E18.10,1x,E18.10,1x,E18.10,1x,E18.10)
515   FORMAT(f6.1,1x,f12.8,1x,f8.6,1x,I4)
615   FORMAT(5(1x,E15.8))
715   FORMAT(4(1x,E15.8))
C
C*****************************************************************************
C*     COMPUTE ALL TOVS SPECIFIC CONSTANTS/COEFFS   
C*****************************************************************************                                                                         *
C     -----------------------------------------------------------------
C
C*         4.1  STORE HIRS PLANCK FUNCTION COEFFICIENTS.
C
      DO 430 JSAT=INSAT + 1, INSAT + KNSAT
      DO 410 JCH=1,IHIR
           BCON1(JCH,JSAT)=ZPCON1*WVNUM(JCH,JSAT)**3
           BCON2(JCH,JSAT)=ZPCON2*WVNUM(JCH,JSAT)
 410  CONTINUE
 430  CONTINUE
C
C     -----------------------------------------------------------------
C
C*         5.1  STORE MSU FREQUENCIES IN GHZ
C
      DO 540 JSAT=INSAT + 1,INSAT + KNSAT
      DO 510 JCH=1,IMSU
           FRQMSU(JCH,JSAT)=WVNUM(JCH+JPHIR,JSAT)*ZPEEDL/1.0E9
 510  CONTINUE
C
C*         5.3  CALCULATE MSU PLANCK FUNCTION COEFFS
C
      DO 530 JCH=1,IMSU
           BCON1(JCH+JPHIR,JSAT)=ZPCON1*WVNUM(JCH+JPHIR,JSAT)**3
           BCON2(JCH+JPHIR,JSAT)=ZPCON2*WVNUM(JCH+JPHIR,JSAT)
 530  CONTINUE
 540  CONTINUE
C
C     -----------------------------------------------------------------
C*         6.   SET UP SSU CHANNEL DATA.
C               --- -- --- ------- ----
C
C*         6.2  CALCULATE SSU PLANCK FUNCTION COEFFS
C
      IOFF=JPHIR+JPMSU
      DO 640 JSAT=INSAT + 1,INSAT + KNSAT
      DO 620 JCH=1,ISSU
           BCON1(JCH+IOFF,JSAT)=ZPCON1*WVNUM(JCH+IOFF,JSAT)**3
           BCON2(JCH+IOFF,JSAT)=ZPCON2*WVNUM(JCH+IOFF,JSAT)
 620  CONTINUE
 640  CONTINUE
C
C*         7.  SET UP SATELLITE GEOMETRY CONSTANTS
C              --- -- --------- -------- ----------
      DO 710 JSAT=INSAT + 1,INSAT + KNSAT
           HTSAT(JSAT)=ZHTSAT(JSAT)          ! SATELLITE HEIGHT
           RATOE(JSAT)=(REARTH+HTSAT(JSAT))/REARTH
 710  CONTINUE
C
C
C*         8.  SET UP IR EMISSIVITIES
C              --- -- -- ------------            
      DO 810 JSAT=INSAT + 1,INSAT + KNSAT
           DO 820 J1=1,JPST
                DO 830 J2=1,JPCH
                     EMSIR(J2,J1,JSAT)=1.  ! Set IR emissivity
 830            CONTINUE
 820       CONTINUE
 810  CONTINUE
C     -----------------------------------------------------------------
C
      CLOSE(IU1)
      RETURN

 999  CALL ABOR1(' TOVSCODE: NOAA RT FILE OPEN PROBLEM')     
C
      RETURN
      END
