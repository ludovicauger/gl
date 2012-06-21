      SUBROUTINE SPRSLEVK(PRES,KLEV,PFRAC,KNPF,KLAPF,PPRES,KPROF,JPCHAN)
C
C**** *PRSLEVK* - K OF LOCATION GIVEN PRES ON ARRAY OF FIXED LEVELS.
C
C     PURPOSE.
C     --------
C          K OF ROUTINE TO
C          FIND THE INDICES AND FRACTIONAL LEVELS LOCATING
C          GIVEN PRESSURES ON AN ARRAY OF FIXED PRESSURE LEVELS.
C
C**   INTERFACE.
C     ----------
C          *CALL* *PRSLEVK(PRES,KLEV,PFRAC,KNPF,KPROF,JPCHAN,KLAPF,PPRES)*
C               *PRES*  -  OUTPUT ARRAY OF ADS OF PRESSURES
C               *KLEV*  -  INPUT ARRAY OF LEVEL INDICES (NEAREST
C                          LEVELS .GE. GIVEN PRESSURES)
C               *PFRAC* -  INPUT ARRAY OF ADS OF FRACTIONS BY WHICH
C                          GIVEN PRESSURES ARE BETWEEN LEVEL KLEV AND
C                          ADJACENT LEVEL OF LOWER PRESSURE
C               *KNPF*  -  NO. OF PRESSURES TO BE PROCESSED.
C               *KLAPF* -  INPUT LENGTH OF ATMOSPHERIC PROFILE VECTOR.
C               *PPRES* -  INPUT ARRAY OF PRESSURE LEVELS.          .
C               *KPROF* -  INPUT ARRAY OF PROFILE INDICES (*JPCHAN*)
C               *JPCHAN* - INPUT NUMBER OF RADIANCES 
C          EXCEPTION: IF PRESSURE GREATER THAN HIGHEST VALUE IN FIXED,
C          LEVELS, SET *KLEV*=LAST LEVEL, AND THEN *PFRAC* IS NEGATIVE.
C
C     METHOD.
C     -------
C          LINEAR INTERPOLATION IN PRESSURE.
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
C          J.R.EYRE       *ECMWF*        6/12/90.
C
C     MODIFICATIONS.
C     --------------
C          15/6/93.  RTATOV.
C
      USE YOMCHAN
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
      REAL PRES(*),PFRAC(*),PPRES(*)
      INTEGER KLEV(*),KPROF(*)
C
C     -----------------------------------------------------------------
C*         1.   FIND NEAREST LEVEL AND CALCULATE FRACTIONAL PRESSURE.
C               ---- ------- ----- --- --------- ---------- --------
 100  CONTINUE
      DO 120 J=1,NCHAN                         !
           JPK=KPROF(J)
           ILEV=KLEV(JPK)                       !
           PRES(J)=PRES(J)-PFRAC(J)/(PPRES(ILEV)-PPRES(ILEV-1))      !
           PFRAC(J)=0.
 120  CONTINUE                                !
C
C     -----------------------------------------------------------------
C
      RETURN
      END



