      SUBROUTINE GOESCF(KERR,MSAT,KIDSAT,KNSAT)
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
C               *MSAT*  -  SATELLITE TYPE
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
C     Rose Munro (Dec 97) MSAT altered to be an input parameter
C
      RETURN
      END
