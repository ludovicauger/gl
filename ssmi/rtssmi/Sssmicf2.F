      SUBROUTINE SSSMICF(KIO,KERR,KIDSAT,KNSAT)
C
C**** *SSMICF* - INITIALISE SATELLITE-DEPENDENT DATA FOR SSM/I.
C
C     PURPOSE.
C     --------
C          TO INITIALISE SATELLITE-DEPENDENT DATA AND COEFFICIENTS
C          FOR SSM/I RT ROUTINES FOR ALL SATELLITES.
C
C**   INTERFACE.
C     ----------
C          *CALL* *SSMICF(KERR,KIDSAT,KNSAT)*
C               *KIO*   - FORTRAN LOGICAL UNIT FOR IO
C               *KERR*  -  ERROR FLAG, RETURNS *KERR.NE.*0 IF ERROR.
C               *KIDSAT* - INPUT ARRAY OF SATELLITES TO BE PROCESSED
C                          TIROS-N=5, NOAA-6=6, NOAA-7=7, ETC
C               *KNSAT* -  NUMBER OF SATELLITES TO BE PROCESSED
C          PUTS OUTPUT IN *COMMON*S * /PRFREF/,/TAUCFN/,/TOVCHN/,*
C          * /SSMIFRQ/ *.
C
C     METHOD.
C     -------
C          SEE REFERENCES.
C
C     EXTERNALS.
C     ----------
C          SSSMIPAR
C
C     REFERENCE.
C     ----------
C          NOT YET AVAILABLE.
C
C     AUTHOR.
C     -------
C          J.R.EYRE       *ECMWF*        06/07/90.
C          L.PHALIPPOU    *ECMWF*        30/05/95
C
C     MODIFICATIONS.
C     --------------
C          30/05/95  CHANGES FOR SSM/I (L.P)
C          11/03/96  INPUT FILE FOR GAS ABS COEF IS FORMATTED (L.P)
C          08/07/96  FORTRAN LOGICAL IUNIT IS ADDED
C
      USE YOMCHAN
      IMPLICIT NONE
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "Scparam.h"
#include "Staucfn.h"
#include "Stovchn.h"
#include "Sssmifrq.h"
#include "Scosmic.h"
#include "Sprfref.h"
#include "files.h"
C
C INTERFACE
      INTEGER KIO,KERR,KIDSAT(*),KNSAT           
C
C EXTERNAL
      EXTERNAL SSSMIPAR
C      
C LOCAL      
      REAL ZSSMI(6)
      REAL ZCFO(JPNSAT*JPCH*JPLEV*JPNSAT)
C      
      REAL ZPEEDL,ZPCON1,ZPCON2
      DATA ZPEEDL/2.998E10/,ZPCON1/1.1911E-5/,ZPCON2/1.4388/
C          SPEED OF LIGHT IN CM/S  AND
C          PLANCK FUNCTION CONSTANTS IN MW/M**2/SR/CM**-1 AND K/CM**-1
C
      INTEGER ICH1,ICH2,ICOFM,ICOFW,ICOFO,ILEV
      DATA ICH1/4/,ICH2/5/,ICOFM/14/,ICOFW/14/,ICOFO/4/,ILEV/40/
C      
      INTEGER IKCHAN(JPCH)
      DATA IKCHAN/1,2,3,4,5,6,7,8,9/
      REAL ZTBSKY(JPCH)
      DATA ZTBSKY/JPCH*2.7/       ! COSMIC BACKGROUND  
C            
      INTEGER ICH,JSAT,ISAT,JK,JJ,JI,J,J1,JCH,ICHAN,IAUX,JKEX
C
C OUTPUTS
      EQUIVALENCE (ZCFO,CFO)
C      
C     -----------------------------------------------------------------
C*         1.   OPEN AND READ MIXED GAS TRANS COEFFS AND REF PROFILE.
C               ---- --- ---- ----- --- ----- ------ --- --- -------
 100  CONTINUE
      IF (NCHAN.GT.JPCH) THEN
           KERR=3
           RETURN
      ENDIF
      IF (ILEV.NE.JPLEV) THEN
           KERR=4
           RETURN
      ENDIF
      IF (ICOFM.NE.JPCOFM) THEN
           KERR=5
           RETURN
      ENDIF
      IF (NCHAN.EQ.7) THEN
           ICH=ICH1
           JKEX=2
      ELSE IF (NCHAN.EQ.9) THEN
           ICH=ICH2
           JKEX=3
      ELSE
           WRITE(6,*)'***SSMICF : ICH UNDEFINED FOR NCHAN= ',NCHAN
           STOP
      ENDIF
C
C
      DO 115 JSAT=1,KNSAT
      ISAT=KIDSAT(JSAT)                    ! FOR SSM/I: First is F-8
      IF (ISAT.LT.1.OR.ISAT.GT.JPSAT) THEN
           KERR=9
           RETURN
      ENDIF
C      
      OPEN (KIO,FILE=FILCMIX,ACCESS='SEQUENTIAL',FORM='FORMATTED')
C      
      IAUX=0
      DO 110 JK=1,ICH
         IAUX=IAUX+1
         READ (UNIT=KIO,FMT=1000)
     *           ((CFM(JI,JJ,IAUX,JSAT),JI=1,ICOFM),JJ=1,ILEV)
         IF (JK.NE.JKEX) THEN  ! dual polarized except channel JKEX
           IAUX=IAUX+1
           DO JI=1,ICOFM
             DO JJ=1,ILEV
               CFM(JI,JJ,IAUX,JSAT)=CFM(JI,JJ,IAUX-1,JSAT)
             ENDDO
           ENDDO
         ENDIF
C         
 110  CONTINUE
      READ (UNIT=KIO,FMT=1000) (TREF(J),J=1,ILEV),(WREF(J),J=1,ILEV)
C          NOTE: RELIES ON REF PROFILE SAME FOR ALL SATELLITES
 115  CONTINUE
C
      CLOSE (KIO)
C      
C     -----------------------------------------------------------------
C*         2.   OPEN AND READ WATER VAPOUR TRANSMITTANCE COEFFS.
C               ---- --- ---- ----- ------ ------------- ------
 200  CONTINUE
      IF (ICOFW.NE.JPCOFW) THEN
           KERR=6
           RETURN
      ENDIF
C
      OPEN (KIO,FILE=FILCWAT,ACCESS='SEQUENTIAL',FORM='FORMATTED')
C
      DO 215 JSAT=1,KNSAT
      IAUX=0
      DO 210 JK=1,ICH
         IAUX=IAUX+1
         READ (UNIT=KIO,FMT=1000)
     *           ((CFW(JI,JJ,IAUX,JSAT),JI=1,ICOFW),JJ=1,ILEV)
         IF (JK.NE.JKEX) THEN  ! dual polarized except channel JKEX
           IAUX=IAUX+1
           DO JI=1,ICOFW
             DO JJ=1,ILEV
               CFW(JI,JJ,IAUX,JSAT)=CFW(JI,JJ,IAUX-1,JSAT)
             ENDDO
           ENDDO
         ENDIF
 210  CONTINUE
 215  CONTINUE
C
      CLOSE (KIO)
C
C     -----------------------------------------------------------------
C*         3.   IITIALIZE HIRS OZONE COEFFICIENTS.
C               --------- --- ------ -------------
C               (ozone is not needed for SSM/I)
 300  CONTINUE
C     CFO(*) is initialized to zero
      DO J1=1,JPCOFO*NCHAN*JPLEV*JPNSAT
        ZCFO(J1)=0.
      ENDDO
C      
C     -----------------------------------------------------------------
C*         4.   READ IN OTHER HIRS CHANNEL DATA.
C               ---- -- ----- ---- ------- ----
C
C     -----------------------------------------------------------------
C*         5.   OPEN AND READ IN SSM/I CHANNEL DATA.
C               ---- --- ---- -- ----- ------- ----
 500  CONTINUE
      DO 540 JSAT=1,KNSAT
C
C*         5.1  STORE SSM/I FREQUENCIES IN GHZ
C
        IF (NCHAN.GT.JPCH) THEN
           KERR=8
           RETURN
        ENDIF
        DO 510 JCH=1,NCHAN
           ICHAN=JCH
           CALL SSSMIPAR(ICHAN,ZSSMI)
           FRQMIC(JCH,JSAT)=ZSSMI(1)
           NPOL(JCH,JSAT)=NINT(ZSSMI(6))
           FRQMIC2(JCH,JSAT)=FRQMIC(JCH,JSAT)**2
 510    CONTINUE
C
C*         5.2  STORE SSMI GAMMAS
C
        DO 520 JCH=1,NCHAN
           GAMMA(JCH,JSAT)=1.
 520    CONTINUE
C
C*         5.3  CALCULATE SSMI PLANCK FUNCTION COEFFS
C
        DO 530 JCH=1,NCHAN
           WVNUM(JCH,JSAT)=FRQMIC(JCH,JSAT)*1.0E9/ZPEEDL
           BCON1(JCH,JSAT)=ZPCON1*WVNUM(JCH,JSAT)**3
           BCON2(JCH,JSAT)=ZPCON2*WVNUM(JCH,JSAT)
           TC1(JCH,JSAT)=0.
           TC2(JCH,JSAT)=1.
 530    CONTINUE
C 
C*         5.4  SET UP COSMIC BACKGROUND
C
         CALL SPLNCX(RDSKY,IKCHAN,ZTBSKY,NCHAN,JSAT)

 540  CONTINUE
C
C
1000  FORMAT (4F18.10)
      RETURN
      END


