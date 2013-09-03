C Copyright 1981-2007 ECMWF
C 
C Licensed under the GNU Lesser General Public License which
C incorporates the terms and conditions of version 3 of the GNU
C General Public License.
C See LICENSE and gpl-3.0.txt for details.
C

      INTEGER FUNCTION ELLSEC2(KGRIB,KLENG,INSPT,KSEC0,KSEC2,IBITS,
     X                         LQUASI)
C
C---->
C**** ELLSEC2P
C
C     PURPOSE
C     _______
C
C     Encodes GRIB section 2 values for lat/long grid fields.
C
C     INTERFACE
C     _________
C
C     IRET = ELLSEC2(KGRIB,KLENG,INSPT,KSEC0,KSEC2,IBITS,LQUASI))
C
C     Input parameters
C     ________________
C
C     KGRIB   - GRIB product built so far (upto octet 6). 
C     KLENG   - Length of KGRIB.
C     INSPT   - Bit position of GRIB product built so far.
C     KSEC0   - GRIB section 0 description.
C     KSEC2   - GRIB section 2 description.
C     IBITS   - Number of bits per element in KGRIB.
C     LQUASI  - .TRUE. if gaussian grid is quasi-regular (reduced).
C     
C
C     Output parameters
C     ________________
C
C     KGRIB   - Updated GRIB product to end of section 2.
C     INSPT   - Updated bit position of GRIB product built so far.
C     IRET    - Function return status code, 0 = OK
C
C     Common block usage
C     __________________
C
C     None.
C
C     Method
C     ______
C
C     Packs values given in KSEC2 into KGRIB and updates bit
C     pointer INSPT.
C
C     Externals
C     _________
C
C     CSGNBT  - Set the sign bit.
C     INXBIT  - Insert bit data.
C
C
C     AUTHOR
C     ______
C
C     J.D.Chambers       ECMWF     February 1999
C
C     MODIFICATIONS
C     _____________
C
C     None.
C
C----<
C     _______________________________________________________
C
C     Section 0. Definition of variables.
C     _______________________________________________________
C
      IMPLICIT NONE
C
#include "grprs.h"
C
C     Parameters
C
      INTEGER JP16SET
      PARAMETER ( JP16SET = 2**16 - 1 ) 
C                            ^---> 65535    =   FFFF(hex)
C
C     Function arguments
C
      INTEGER KGRIB,KLENG,INSPT,KSEC0,KSEC2,IBITS
      DIMENSION KGRIB(*),KSEC0(*),KSEC2(*)
      LOGICAL LQUASI
C
C     Local variables
C
      INTEGER ILALO(2), IRET, IRESOL
C
C     _______________________________________________________
C
C     Section 1.    Initialization.
C     _______________________________________________________
C
  100 CONTINUE
C
      ELLSEC2 = 0
C
C     _______________________________________________________
C
C     Section 2.    Pack section 2 octets.
C     _______________________________________________________
C
  200 CONTINUE
C
C     Octets 7 - 8  : Ni - number of points along a parallel.
C     Octets 9 - 10 : Nj - number of points along a meridian.
C     Two 16 bit fields.
C
C     WARNING!!
C     For quasi-regular grids, it is here assumed that Ni is variable,
C     i.e. that the number of points along a parallel is variable but
C     that the number of points along a meridian is fixed.
C
C     For quasi-regular grids Ni is set to all 1 bits, as
C     the number of points is different on different parallels.
C
C     Set to all 1 bits.
C
      IF( LQUASI ) KSEC2(2) = JP16SET
C
      CALL INXBIT(KGRIB,KLENG,INSPT,KSEC2(2),2,IBITS, 16,'C',IRET)
      IF( IRET.NE.0) THEN
        ELLSEC2 = 1
        WRITE(GRPRSM,*) 'ELLSEC2: Error inserting/extracting'
        WRITE(GRPRSM,*)
     X    'ELLSEC2: number of pts along parallel or meridian.'
        WRITE(GRPRSM,*) 'ELLSEC2: Return code = ', IRET
        GO TO 900
      ENDIF
C
C     Octets 11 - 13 : La1 - latitude of first grid point.
C     Octets 14 - 16 : Lo1 - longitude of first grid point.
C     Two 24 bit fields.
C
C     Set sign bit to 1, if value is negative.
C
      CALL CSGNBT( ILALO(1), KSEC2(4), 24, IRET)
      CALL CSGNBT( ILALO(2), KSEC2(5), 24, IRET)
C
      CALL INXBIT(KGRIB,KLENG,INSPT,ILALO(1),2,IBITS, 24,'C',IRET)
      IF( IRET.NE.0) THEN
        ELLSEC2 = 1
        WRITE(GRPRSM,*) 'ELLSEC2: Error inserting/extracting'
        WRITE(GRPRSM,*)
     X    'ELLSEC2: latitude or longitude of first grid pt.'
        WRITE(GRPRSM,*) 'ELLSEC2: Return code = ', IRET
        GO TO 900
      ENDIF
C
C     Octet 17 : Resolution and components flag.
C     One 8 bit field.
C
      IRESOL = KSEC2(6)+KSEC2(18)+KSEC2(19)
C
      CALL INXBIT(KGRIB,KLENG,INSPT,IRESOL,1,IBITS, 8,'C',IRET)
      IF( IRET.NE.0) THEN
        ELLSEC2 = 1
        WRITE(GRPRSM,*) 'ELLSEC2: Error inserting/extracting'
        WRITE(GRPRSM,*) 'ELLSEC2: components flag.'
        WRITE(GRPRSM,*) 'ELLSEC2: Return code = ', IRET
        GO TO 900
      ENDIF
C
C     Octets 18 - 20 : La2 - latitude of last grid point.
C     Octets 21 - 23 : Lo2 - longitude of last grid point.
C     Two 24 bit fields.
C
C     Set sign bit to 1, if value is negative.
C
      CALL CSGNBT( ILALO(1), KSEC2(7), 24, IRET)
      CALL CSGNBT( ILALO(2), KSEC2(8), 24, IRET)
C
C     Insert / extract fields.
C
      CALL INXBIT(KGRIB,KLENG,INSPT,ILALO(1),2,IBITS, 24,'C',IRET)
      IF( IRET.NE.0) THEN
        ELLSEC2 = 1
        WRITE(GRPRSM,*) 'ELLSEC2: Error inserting/extracting'
        WRITE(GRPRSM,*)
     X    'ELLSEC2: latitude or longitude of last grid point.'
        WRITE(GRPRSM,*) 'ELLSEC2: Return code = ', IRET
        GO TO 900
      ENDIF
C
C     Octets 24 - 25 : Di - i direction increment.
C     One 16 bit field.
C
C     For quasi-regular grids all Di bits are set to 1, as
C     the increment is different on different parallels.
C
C     If field not given, set to all bits to 1.
C
Ce    Set to all 1 bits.
      IF( LQUASI) KSEC2(9) = JP16SET
Ce
Ce    If increments not given, set all bits to 1.
      IF( KSEC2(6).EQ.0) KSEC2(9) = JP16SET
C
      CALL INXBIT(KGRIB,KLENG,INSPT,KSEC2(9),1,IBITS, 16,'C',IRET)
      IF( IRET.NE.0) THEN
        ELLSEC2 = 1
        WRITE(GRPRSM,*) 'ELLSEC2: Error inserting/extracting'
        WRITE(GRPRSM,*) 'ELLSEC2: i direction increment.'
        WRITE(GRPRSM,*) 'ELLSEC2: Return code = ', IRET
        GO TO 900
      ENDIF
C
C     Octets 26 - 27 : Dj - j direction increment.
C     One 16 bit field.
C
C     If field not given, set to all bits to 1.
C
      IF( KSEC2(6).EQ.0) KSEC2(10) = JP16SET
C
      CALL INXBIT(KGRIB,KLENG,INSPT,KSEC2(10),1,IBITS, 16,'C',IRET)
      IF( IRET.NE.0) THEN
        ELLSEC2 = 1
        WRITE(GRPRSM,*) 'ELLSEC2: Error inserting/extracting'
        WRITE(GRPRSM,*) 'ELLSEC2: j direction increment.'
        WRITE(GRPRSM,*) 'ELLSEC2: Return code = ', IRET
        GO TO 900
      ENDIF
C
C     Octet 28 : Scanning mode flags.
C     One 8 bit field.
C
      CALL INXBIT(KGRIB,KLENG,INSPT,KSEC2(11),1,IBITS, 8,'C',IRET)
      IF( IRET.NE.0) THEN
        ELLSEC2 = 1
        WRITE(GRPRSM,*) 'ELLSEC2: Error inserting/extracting'
        WRITE(GRPRSM,*) 'ELLSEC2: scanning mode flags.'
        WRITE(GRPRSM,*) 'ELLSEC2: Return code = ', IRET
        GO TO 900
      ENDIF
C
C     Fix-up for flag which was different in Experimental Edition.
C
      IF( KSEC0(2).EQ.-1.AND.KSEC2(11).EQ.1) KSEC2(11) = 0
C
C     Octets 29 - 32 : Reserved.
C     Two 16 bit fields.
C
Ce    Set bits to 0.
C
      CALL INXBIT(KGRIB,KLENG,INSPT, 0, 1,IBITS, 32,'C',IRET)
      IF( IRET.NE.0) THEN
        ELLSEC2 = 1
        WRITE(GRPRSM,*) 'ELLSEC2: Error inserting dummy zero.'
        WRITE(GRPRSM,*) 'ELLSEC2: Return code = ', IRET
        GO TO 900
      ENDIF
C
C     _______________________________________________________
C
C     Section 9. Return to calling routine.
C     _______________________________________________________
C
  900 CONTINUE
      RETURN
      END
