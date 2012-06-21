      SUBROUTINE SPRSLEV(PRES,KLEV,PFRAC,KNPF,KLAPF,PPRES)
C
C**** *PRSLEV* - LOCATE GIVEN PRESSURES ON ARRAY OF FIXED LEVELS.
C
C     PURPOSE.
C     --------
C          FINDS THE INDICES AND FRACTIONAL LEVELS LOCATING
C          GIVEN PRESSURES ON AN ARRAY OF FIXED PRESSURE LEVELS.
C
C**   INTERFACE.
C     ----------
C          *CALL* *PRSLEV(PRES,KLEV,PFRAC,KNPF,KLAPF,PPRES)
C               *PRES*  -  INPUT ARRAY OF PRESSURES TO BE LOCATED
C               *KLEV*  -  OUTPUT ARRAY OF LEVEL INDICES (NEAREST
C                          LEVELS .GE. GIVEN PRESSURES)
C               *PFRAC* -  OUTPUT ARRAY OF FRACTIONS BY WHICH GIVEN
C                          PRESSURES ARE BETWEEN LEVEL KLEV AND
C                          ADJACENT LEVEL OF LOWER PRESSURE
C               *KNPF*  -  INPUT NO. OF PRESSURES TO BE PROCESSED.
C               *KLAPF* -  INPUT LENGTH OF ATMOSPHERIC PROFILE VECTOR.
C               *PPRES* -  INPUT ARRAY OF PRESSURE LEVELS.          .
C          EXCEPTION: IF PRESSURE GREATER THAN HIGHEST VALUE IN FIXED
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
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
      REAL PRES(*),PFRAC(*),PPRES(*)
      INTEGER KLEV(*)
C
C     -----------------------------------------------------------------
C*         1.   FIND NEAREST LEVEL AND CALCULATE FRACTIONAL PRESSURE.
C               ---- ------- ----- --- --------- ---------- --------
 100  CONTINUE
      DO 120 J=1,KNPF      ! KNPF NOT USED
           DO 110 JL=KLAPF,2,-1
                IF (PRES(J).GT.PPRES(JL)) THEN
                     ILEV=MIN((JL+1),KLAPF)
                     KLEV(J)=ILEV
                     PFRAC(J)=(PPRES(ILEV)-PRES(J))/(PPRES(ILEV)-
     *                         PPRES(ILEV-1))
                     GOTO 115
                ENDIF
 110       CONTINUE
 115       CONTINUE
 120  CONTINUE
C
C     -----------------------------------------------------------------
C
      RETURN
      END



