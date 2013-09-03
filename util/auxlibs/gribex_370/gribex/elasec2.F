C Copyright 1981-2007 ECMWF
C 
C Licensed under the GNU Lesser General Public License which
C incorporates the terms and conditions of version 3 of the GNU
C General Public License.
C See LICENSE and gpl-3.0.txt for details.
C

      INTEGER FUNCTION ELASEC2(KGRIB,KLENG,INSPT,KSEC0,KSEC2,IBITS)
C
C---->
C**** ELASEC2P
C
C     PURPOSE
C     _______
C
C     Encodes GRIB section 2 values for lambert conformal fields.
C
C     INTERFACE
C     _________
C
C     IRET = ELASEC2(KGRIB,KLENG,INSPT,KSEC0,KSEC2,IBITS)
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
C     Function arguments
C
      INTEGER KGRIB,KLENG,INSPT,KSEC0,KSEC2,IBITS
      DIMENSION KGRIB(*),KSEC0(*),KSEC2(*)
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
      ELASEC2 = 0
C
C     _______________________________________________________
C
C     Section 2.    Pack section 2 octets.
C     _______________________________________________________
C
  200 CONTINUE
C
C     Octets 7 - 8  : Ni - number of points along X-axis.
C     Octets 9 - 10 : Nj - number of points along Y-axis.
C     Two 16 bit fields.
C
      CALL INXBIT(KGRIB,KLENG,INSPT,KSEC2(2),2,IBITS, 16,'C',IRET)
      IF( IRET.NE.0 ) THEN
        ELASEC2 = 1
        WRITE(GRPRSM,*) 'ELASEC2 Error inserting'
        WRITE(GRPRSM,*) 'ELASEC2 number of points along X or Y axis.'
        WRITE(GRPRSM,*) 'ELASEC2 Return code = ', IRET
        GOTO 900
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
      IF( IRET.NE.0 ) THEN
        ELASEC2 = 1
        WRITE(GRPRSM,*) 'ELASEC2 Error inserting'
        WRITE(GRPRSM,*)
     X    'ELASEC2 latitude or longitude of first grid pt.'
        WRITE(GRPRSM,*) 'ELASEC2 Return code = ', IRET
        GOTO 900
      ENDIF
C
C     Octet 17 : Resolution and components flag.
C     One 8 bit field.
C
C     Resolution flag ( KSEC2(6) ) is not applicable.
C
      IRESOL = KSEC2(18)+KSEC2(19)+KSEC2(6)
C
      CALL INXBIT(KGRIB,KLENG,INSPT,IRESOL,1,IBITS, 8,'C',IRET)
      IF( IRET.NE.0 ) THEN
        ELASEC2 = 1
        WRITE(GRPRSM,*) 'ELASEC2 Error inserting'
        WRITE(GRPRSM,*) 'ELASEC2 components flag.'
        WRITE(GRPRSM,*) 'ELASEC2 Return code = ', IRET
        GOTO 900
      ENDIF
C
C     Octets 18 - 20 : LoV - orientation of the grid.
C     One 24 bit field.
C
C     Set sign bit to 1, if value is negative.
C 
      CALL CSGNBT( ILALO(1), KSEC2(7), 24, IRET)
C
      CALL INXBIT(KGRIB,KLENG,INSPT,ILALO(1),1,IBITS, 24,'C',IRET)
      IF( IRET.NE.0 ) THEN
        ELASEC2 = 1
        WRITE(GRPRSM,*) 'ELASEC2 Error inserting'
        WRITE(GRPRSM,*)
     X    'ELASEC2 latitude or longitude of last grid point.'
        WRITE(GRPRSM,*) 'ELASEC2 Return code = ', IRET
        GOTO 900
      ENDIF
C
C     Octets 21 - 23 : Dx - X direction grid length.
C     Octets 24 - 26 : Dy - Y direction grid length.
C     Two 24 bit fields.
C
      CALL INXBIT(KGRIB,KLENG,INSPT,KSEC2(9),2,IBITS, 24,'C',IRET)
      IF( IRET.NE.0 ) THEN
        ELASEC2 = 1
        WRITE(GRPRSM,*) 'ELASEC2 Error inserting'
        WRITE(GRPRSM,*) 'ELASEC2 X or Y axis grid length.'
        WRITE(GRPRSM,*) 'ELASEC2 Return code = ', IRET
        GOTO 900
      ENDIF
C
C     Octet 27 : Projection centre flag.
C     One 8-bit field.
C
      CALL INXBIT(KGRIB,KLENG,INSPT,KSEC2(13),1,IBITS, 8,'C',IRET)
      IF( IRET.NE.0 ) THEN
        ELASEC2 = 1
        WRITE(GRPRSM,*) 'ELASEC2 Error inserting'
        WRITE(GRPRSM,*) 'ELASEC2 Projection centre flag.'
        WRITE(GRPRSM,*) 'ELASEC2 Return code = ', IRET
        GOTO 900
      ENDIF
C
C     Octet 28 : Scanning mode flags.
C     One 8 bit field.
C
      CALL INXBIT(KGRIB,KLENG,INSPT,KSEC2(11),1,IBITS, 8,'C',IRET)
      IF( IRET.NE.0 ) THEN
        ELASEC2 = 1
        WRITE(GRPRSM,*) 'ELASEC2 Error inserting'
        WRITE(GRPRSM,*) 'ELASEC2 scanning mode flags.'
        WRITE(GRPRSM,*) 'ELASEC2 Return code = ', IRET
        GOTO 900
      ENDIF
C
C     Fix-up for flag which was different in Experimental Edition.
C
      IF( KSEC0(2).EQ.-1.AND.KSEC2(11).EQ.1) KSEC2(11) = 0
C
C     Octets 29 - 31 : Latin 1.
C     Octets 32 - 34 : Latin 2.
C     Two 24 bit fields.
C
C     Set sign bit to 1, if value is negative.
C 
      CALL CSGNBT( ILALO(1), KSEC2(14), 24, IRET)
      CALL CSGNBT( ILALO(2), KSEC2(15), 24, IRET)
C
      CALL INXBIT(KGRIB,KLENG,INSPT,ILALO(1),2,IBITS, 24,'C',IRET)
      IF( IRET.NE.0 ) THEN
        ELASEC2 = 1
        WRITE(GRPRSM,*) 'ELASEC2 Error inserting'
        WRITE(GRPRSM,*) 'ELASEC2 Latin1 or Latin2 of secants points.'
        WRITE(GRPRSM,*) 'ELASEC2 Return code = ', IRET
        GOTO 900
      ENDIF
C
C     Octets 35 - 37 : Latitude of the southern pole.
C     Octets 38 - 40 : Longitude of the southern pole.
C     Two 24 bit fields.
C
C     Set sign bit to 1, if value is negative.
C 
      CALL CSGNBT( ILALO(1), KSEC2(20), 24, IRET)
      CALL CSGNBT( ILALO(2), KSEC2(21), 24, IRET)
C
      CALL INXBIT(KGRIB,KLENG,INSPT,ILALO(1),2,IBITS, 24,'C',IRET)
      IF( IRET.NE.0 ) THEN
        ELASEC2 = 1
        WRITE(GRPRSM,*) 'ELASEC2 Error inserting'
        WRITE(GRPRSM,*) 'ELASEC2 latitude/longitude of southern pole.'
        WRITE(GRPRSM,*) 'ELASEC2 Return code = ', IRET
        GOTO 900
      ENDIF
C
C     Octets 41 - 42 : Reserved.
C     One 16 bit fields.
C
C     All bits already set to 0.
C     Update bit pointer.
C 
      INSPT = INSPT + 16
C 
C     _______________________________________________________
C
C     Section 9. Return to calling routine.
C     _______________________________________________________
C
  900 CONTINUE
      RETURN
      END
