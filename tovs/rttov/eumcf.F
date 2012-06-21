      SUBROUTINE EUMCF(KERR,MSAT,KIDSAT,KNSAT)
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
C          *CALL* *EUMCF(KERR,KIDSAT,KNSAT)*
C               *KERR*  -  ERROR FLAG, RETURNS *KERR.NE.*0 IF ERROR.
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
C
      USE DISTIO , ONLY : MRFSFILE
      USE YOMLUN , ONLY : NULOUT

      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
#include "cparam.h"
#include "taucfn.h"
#include "tovchn.h"
#include "msufrq.h"
#include "prfref.h"
#include "geocon.h"
#include "emisir.h"
C
           CHARACTER*6  head1
           CHARACTER*10 head2
           CHARACTER*1  header
           CHARACTER*78 header1

           CHARACTER(LEN=255) :: filename

           INTEGER MSAT,INSAT
           INTEGER STATUS(27,JPNSAT)
           INTEGER SATID
           REAL ZHBUF(506),ZMBUF(732),ZSSUWV(3)
           INTEGER KIDSAT(*)
           REAL ZHTSAT(JPNSAT)                 ! SAT HEIGHT
           LOGICAL GET
           DATA REARTH/6371.03/               ! RADIUS OF EARTH
           DATA ICH/27/,ICOFM/14/,ICOFW/14/,ICOFO/4/,ILEV/40/
           DATA IHIR/19/,IMSU/4/,ISSU/3/
C          IHIR IS 19 BECAUSE FILES HAVE RECORDS ONLY FOR CHANS 1-19
CM         DATA IUMIX,IUH2O,IUHIR,IUMSU/15,16,13,14/
************************************************************************************
* READ TRANSMISSION COEFFICIENTS,GAMMAS,WAVENUMBERS                                *
************************************************************************************

      INSAT = MSAT
      IF (KNSAT.GT.JPMET) THEN
           WRITE(NULOUT,*)'EUMCF: too many METEOSAT sat ids '
           KERR=2
           RETURN
      ENDIF
      IF (ICH.NE.JPCH)KERR=3
      IF (ILEV.NE.JPLEV)KERR=4
      IF (ICOFM.NE.JPCOFM)KERR=5
      IF (ICOFW.NE.JPCOFW)KERR=6
C
      IF(KERR.NE.0)RETURN
C            
      DO 5 JSAT = 1 , KNSAT
      IF ((KIDSAT(JSAT) - 4).LT.1.OR.(KIDSAT(JSAT) - 4).GT.JPMET) THEN
           KERR=9
           WRITE(NULOUT,*)'EUMCF: METEOSAT satid problem'
           RETURN
      ENDIF
 5    CONTINUE      
C       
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
115   continue
C...now skip over early satellite records not interested in
      do 15 JSAT=1,JPMET
C
      IF(LLIEEE)THEN      
        read (IU1)SATID,IJPCH,IILEV
        IF(IJPCH.NE.JPCH .OR. IILEV.NE.ILEV) THEN
            KERR = 11
            RETURN
        ENDIF
      ELSE
        read(IU1,104)head1,SATID,head2
        read(IU1,105)header,NUMHD,NUMDT,header1
        do 1 I=1,NUMHD-1
          read(IU1,*)
1       continue
      ENDIF
C      
      IF((SATID - 4).LE.0 .OR. (SATID - 4).GT. JPMET)THEN
          KERR = 9
          RETURN
      ENDIF
C..is this a satellite we want?
      GET = .FALSE.
      DO 116 JJSAT = 1 , KNSAT 
      IF (SATID .EQ. KIDSAT(JJSAT))THEN
        GET = .TRUE.
        MSAT = MSAT+1 
      ENDIF
 116  CONTINUE
C..................................................................... 
      IF(LLIEEE)THEN
        IF (GET) THEN   !-------read all records-----------------
          READ(IU1)ZPEEDL,ZPCON1,ZPCON2,ZHTSAT(MSAT)
          READ(IU1)M,STATUS(:,MSAT),WVNUM(:,MSAT),
     &    TC1(:,MSAT),TC2(:,MSAT),GAMMA(:,MSAT)
          read(IU1)PREF(:,MSAT),TREF(:,MSAT),
     &             WREF(:,MSAT),OZREF(:,MSAT)
          read(IU1)(CFM(JI,:,:,MSAT),JI=1,5)
          read(IU1)(CFW(JI,:,:,MSAT),JI=1,5)
          read(IU1)(CFO(I,:,:,MSAT),I=1,4)
        ELSE
          READ(IU1)
          READ(IU1)
          READ(IU1)
          READ(IU1)
          READ(IU1)
          READ(IU1)
        ENDIF
      ELSE
        IF(GET)THEN
        read(IU1,*)
        read(IU1,215)ZPEEDL,ZPCON1,ZPCON2,ZHTSAT(MSAT)
        read(IU1,*)
        read(IU1,315)SEM1,SEM2,SEM3,SEM4
        read(IU1,*)
        read(IU1,*)
        do 16 JCH=1,JPCH
         read(IU1,415)M,STATUS(JCH,MSAT),WVNUM(JCH,MSAT),
     *   TC1(JCH,MSAT),TC2(JCH,MSAT),GAMMA(JCH,MSAT)
16      continue
        read(IU1,*)
        do 17 I=1,ILEV
         read(IU1,515)PREF(I,MSAT),TREF(I,MSAT),
     &                WREF(I,MSAT),OZREF(I,MSAT)
17      continue
        read(IU1,*)
        do 18 JK=1,JPCH
        do 19 JJ=1,ILEV
         read(IU1,615)(CFM(JI,JJ,JK,MSAT),JI=1,5)
         read(IU1,615)(CFM(JI,JJ,JK,MSAT),JI=6,10)
19      continue
18      continue
        read(IU1,*)
        do 20 JK=1,JPCH
        do 21 JJ=1,ILEV
         read(IU1,615)(CFW(JI,JJ,JK,MSAT),JI=1,5)
         read(IU1,615)(CFW(JI,JJ,JK,MSAT),JI=6,10)
21      continue
20      continue
        read(IU1,*)
        do 22 J=1,JPCH 
        do 23 JL=1,ILEV
         read(IU1,715)(CFO(I,JL,J,MSAT),I=1,4)
23      continue
22      continue
C
      ELSE         !------don't want this satellite so skip over data--
       DO 24 IREC = 1 , NUMDT
         READ(IU1,*)
 24    CONTINUE
      ENDIF
      ENDIF
15    continue     !--------end of satellite block -----------------
C
104   format(A6,I2,5x,A10)
105   format(A1,I1,1X,I4,A73)
108   format(//)
215   format(E10.4,1x,E10.4,1x,E10.4,1x,E10.2)
315   format(f10.8,1x,f10.8,1x,f10.8,1x,f10.8)
415   format(I2,1x,I1,1x,E18.10,1x,E18.10,1x,E18.10,1x,E18.10)
515   format(f6.1,1x,f12.8,1x,f8.6,1x,I4)
615   format(5(1x,E15.8))
715   format(4(1x,E15.8))
C***********************************************************************************
C*    Compute all METEOSAT specific constants                                                                               *
C***********************************************************************************
 400  CONTINUE
C 
      DO 420 JSAT = INSAT + 1 , INSAT + KNSAT
C
C*         4.1  STORE  PLANCK FUNCTION COEFFICIENTS.
C
      DO 410 JCH=1,JPCH
           BCON1(JCH,JSAT)=ZPCON1*WVNUM(JCH,JSAT)**3
           BCON2(JCH,JSAT)=ZPCON2*WVNUM(JCH,JSAT)
 410  CONTINUE
C
C     -----------------------------------------------------------------
C
C*        4.2  SET UP SATELLITE GEOMETRY CONSTANTS
C              --- -- --------- -------- ----------
           HTSAT(JSAT)=ZHTSAT(JSAT)          ! SATELLITE HEIGHT
           RATOE(JSAT)=(REARTH+HTSAT(JSAT))/REARTH
 420  CONTINUE         
C
C*         5.  SET UP IR EMISSIVITIES
C              --- -- -- ------------ 
         DO 510 JSAT = INSAT + 1 , INSAT + KNSAT
           DO 520 J1=1,JPST
                DO 530 J2=1,JPCH
                     EMSIR(J2,J1,JSAT)=1.  ! Set IR emissivity
 530            CONTINUE
 520       CONTINUE
 510     CONTINUE
C
C     -----------------------------------------------------------------
C
      CLOSE(IU1)
      RETURN

 999  CALL ABOR1(' TOVSCODE: METEOSAT RT FILE OPEN PROBLEM')     
C      
      RETURN
      END

