      SUBROUTINE GOESCF(KERR,KIDSAT,KNSAT)
C
C**** *GOESCF* - INITIALISE SATELLITE-DEPENDENT DATA FOR GOES.
C
C     PURPOSE.
C     --------
C          TO INITIALISE SATELLITE-DEPENDENT DATA AND COEFFICIENTS
C          FOR RTTOV ROUTINES FOR ALL GOES SATELLITES.
C
C**   INTERFACE.
C     ----------
C          *CALL* *GOESCF(KERR,KIDSAT,KNSAT)*
C               *KERR*  -  ERROR FLAG, RETURNS *KERR.NE.*0 IF ERROR.
C               *KIDSAT* - INPUT ARRAY OF SATELLITES TO BE PROCESSED
C                          GOES-8=8,GOES-9=9 etc
C               *KNSAT* -  NUMBER OF SATELLITES TO BE PROCESSED (max of 4)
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
C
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
           CHARACTER*6 HEAD1
           CHARACTER*7 HEAD2
           CHARACTER*1 HEADER
           CHARACTER*78 HEADER1
           REAL P(JPLEV)
           INTEGER OZ(JPLEV)
           INTEGER STATUS(27,JPNSAT)
           INTEGER SATID
C           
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
      IF (KNSAT.GT.MAXGOES) THEN
           PRINT *,' TOO MANY GOES IDs '
           KERR=3
           RETURN
      ENDIF
      IF (ICH.NE.JPCH)KERR=3
      IF (ILEV.NE.JPLEV)KERR=4
      IF (ICOFM.NE.JPCOFM)KERR=5
      IF (ICOFW.NE.JPCOFW)KERR=6
      IF(KERR.NE.0)RETURN
C      
      DO 5 JSAT = 1 , KNSAT
      IF((KIDSAT(JSAT)-7).LT.1.OR.(KIDSAT(JSAT)-7).GT.JPSAT)THEN
           KERR=9
           PRINT *,'GOES SATID PROBLEM'
           RETURN
      ENDIF
 5    CONTINUE      
C       
      INQUIRE(FILE='rt_ieee_goes.dat',EXIST=LLIEEE)
      IF(LLIEEE) THEN
        write(0,*) ' goescf now reading ieee-file'
        OPEN(IU1,STATUS='OLD',ACCESS='SEQUENTIAL',FORM='UNFORMATTED',
     *  FILE='rt_ieee_goes.dat')
      ELSE
        write(0,*) ' goescf now reading ascii-file'
        OPEN(IU1,STATUS='OLD',ACCESS='SEQUENTIAL',FORM='FORMATTED',
     *  FILE='rt_coef_goes.dat')
      ENDIF
C     
115   continue
      MSAT = 7           ! GOES slots 8-11
      do 15 JSAT=1,KNSAT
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
      IF(SATID.LE.0 .OR. SATID .GT. JPSAT)THEN
          KERR = 9
          RETURN
      ENDIF
C..is this a satellite we want?
      GET = .FALSE.
      DO 116 JJSAT = 1 , KNSAT 
      IF (SATID .EQ. KIDSAT(JJSAT))THEN
        GET = .TRUE.
        MSAT = MSAT+1   ! GOES always SLOTS 8/9/10/11 IN COMMON
      ENDIF
 116  CONTINUE
C..................................................................... 
      IF(LLIEEE)THEN
        IF (GET) THEN   !-------read all records-----------------
          READ(IU1)ZPEEDL,ZPCON1,ZPCON2,ZHTSAT(MSAT)
          READ(IU1)M,STATUS(:,MSAT),WVNUM(:,MSAT),
     &    TC1(:,MSAT),TC2(:,MSAT),GAMMA(:,MSAT)
          read(IU1)P(:),TREF(:),WREF(:),OZ(:)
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
         read(IU1,515)P(I),TREF(I),WREF(I),OZ(I)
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
104   format(A6,I2,5x,A7)
105   format(A1,I1,1X,I4,A73)
108   format(//)
215   format(E10.4,1x,E10.4,1x,E10.4,1x,F7.1)
315   format(f10.8,1x,f10.8,1x,f10.8,1x,f10.8)
415   format(I2,1x,I1,1x,E18.10,1x,E18.10,1x,E18.10,1x,E18.10)
515   format(f6.1,1x,f12.8,1x,f8.6,1x,I4)
615   format(5(1x,E15.8))
715   format(4(1x,E15.8))
C***********************************************************************************
C*    Compute all GOES specific constants                                                                          *
C***********************************************************************************
 400  CONTINUE
C 
      DO 420 JSAT = 1 , KNSAT
      MSAT = 7+JSAT   ! GOES always SLOTS 8-11 IN COMMON
C
C*         4.1  STORE  PLANCK FUNCTION COEFFICIENTS.
C
      DO 410 JCH=1,JPCH
           BCON1(JCH,MSAT)=ZPCON1*WVNUM(JCH,MSAT)**3
           BCON2(JCH,MSAT)=ZPCON2*WVNUM(JCH,MSAT)
 410  CONTINUE
C
C     -----------------------------------------------------------------
C
C*        4.2  SET UP SATELLITE GEOMETRY CONSTANTS
C              --- -- --------- -------- ----------
           HTSAT(MSAT)=ZHTSAT(MSAT)          ! SATELLITE HEIGHT
           RATOE(MSAT)=(REARTH+HTSAT(MSAT))/REARTH
 420  CONTINUE         
C
C*         5.  SET UP IR EMISSIVITIES
C              --- -- -- ------------   
          DO 510 JSAT = 1 , KNSAT
           MSAT = 7+JSAT         
           DO 520 J1=1,JPST
                DO 530 J2=1,JPCH
                     EMSIR(J2,J1,MSAT)=1.  ! Set IR emissivity
 530            CONTINUE
 520       CONTINUE
 510      CONTINUE
C
C     -----------------------------------------------------------------
C
      CLOSE(IU1)
C
      RETURN
      END

