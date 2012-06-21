SUBROUTINE SURFPDS


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE PARFPOS  , ONLY : JPOSVSO
USE YOMAFN   , ONLY : CNLSM    ,CNGFIS   ,CNST     ,CNDST    ,&
            &CNCSSW   ,CNCDSW   ,CNSD     ,CNSR     ,CNBSR    ,&
            &CNAL     ,CNEMIS   ,CNSDOG   ,CNVEG    ,CNACOT   ,&
            &CNDPAT   ,CNIVEG   ,CNRSMIN  ,CNARG    ,CNSAB    ,&
            &CND2     ,CNLAI    ,CNZ0H    ,CNBAAL   ,CNALS    ,CNALV
USE YOMFPC   , ONLY : NFPCLI    ,LTRACEFP
USE YOMRFPDS , ONLY : CFPVSO   ,NFPVSO   ,NRFPOS   ,MFPGMO   ,&
            &MFPGNXO  ,MFPGNYO  ,MFPLSMO  ,MFPFISO  ,MFPCSTO  ,&
            &MFPCSWO  ,MFPSDO   ,MFPRSTO  ,MFPRSWO  ,MFPDSTO  ,&
            &MFPDSWO  ,MFPALBO  ,MFPEMIO  ,MFPDEVO  ,&
            &MFPVEGO  ,MFPGZ0O  ,MFPANIO  ,MFPDIRO  ,MFPIVEGO ,&
            &MFPRSMINO,MFPARGO  ,MFPSABO  ,MFPD2O   ,MFPLAIO  ,&
            &MFPZ0HO  ,MFPBSRO  ,MFPBAALO ,MFPALSO  ,MFPALVO
USE YOMPHY   , ONLY : LMPHYS    ,LVGSN
USE YOEPHY   , ONLY : LEPHYS
USE YOMFPG   , ONLY : LFPOSHOR

#ifdef DOC

!**** *SURFPDS*  - INITIALIZE FULL-POS AUXILARY FIELDS DESCRIPTORS

!     PURPOSE.
!     --------
!        INITIALIZE THE DESCRIPTORS OF THE AUXILARY FIELDS NEEDED FOR
!        HORIZONTAL POST-PROCESSING

!**   INTERFACE.
!     ----------
!       *CALL* *SURFPDS*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE.

!        IMPLICIT ARGUMENTS
!        --------------------
!        YOMRFPDS

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified : 96-01-15 R. El Khatib (to write out "real" wind in output 
!                   coordinates (x,y) in case of limited area output)
!        Modified : 96-12-13 R. El Khatib (output geometry needed in any case)
!        Modified : 97-07-23 by Cristina Madeira (ISBA Fields in FULL-POS)
!        Modified : 97-10-01 by Adam Dziedzic(ISBA schema Douville Fields in FULL-POS)
!        R. El Khatib : 98-03-18 Interpolated orography not pre-computed
!        R. El Khatib : 98-08-28 Adiabatic pp.
!        R. El Khatib : 98-09-11 MFPFISO and MFPLSMO for output clim only
!        R. El Khatib : 98-09-11 LFPOSHOR
!        D. Giard     : 00-10-25 albedos for bare ground and vegetation
!        R. Randriamampianina 00-11-17 use of LVGSN
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: IPTR, J, JF


!*       1. DEFAULT VALUES
!           --------------

IPTR=0
MFPLSMO  =0
MFPFISO  =0
MFPCSTO  =0
MFPCSWO  =0
MFPSDO   =0
MFPRSTO  =0
MFPRSWO  =0
MFPDSTO  =0
MFPDSWO  =0
MFPALBO  =0
MFPEMIO  =0
MFPDEVO  =0
MFPVEGO  =0
MFPGZ0O  =0
MFPANIO  =0
MFPDIRO  =0
MFPGMO   =0
MFPGNXO  =0
MFPGNYO  =0
MFPIVEGO =0
MFPRSMINO=0
MFPARGO  =0
MFPSABO  =0
MFPD2O   =0
MFPLAIO  =0
MFPZ0HO  =0
MFPBSRO  =0
MFPBAALO =0
MFPALSO  =0
MFPALVO  =0
DO J=1,JPOSVSO
  CFPVSO(J)=' '
ENDDO


!*       2. CLIMATOLOGICAL OUTPUT FIELDS
!           ----------------------------

IF (NFPCLI > 0) THEN

  IPTR=IPTR+1
  CFPVSO(IPTR)=CNGFIS
  MFPFISO=IPTR

  IF (LMPHYS.OR.LEPHYS) THEN

    IF (NFPCLI >= 1) THEN

      IPTR=IPTR+1
      CFPVSO(IPTR)=CNLSM
      MFPLSMO=IPTR

    ENDIF

    IF (NFPCLI >= 2) THEN

      IPTR=IPTR+1
      CFPVSO(IPTR)=CNST
      MFPCSTO=IPTR

      IPTR=IPTR+1
      CFPVSO(IPTR)=CNDST
      MFPDSTO=IPTR

      IPTR=IPTR+1
      CFPVSO(IPTR)=CNCSSW
      MFPCSWO=IPTR

      IPTR=IPTR+1
      CFPVSO(IPTR)=CNSD
      MFPSDO =IPTR

      IPTR=IPTR+1
      CFPVSO(IPTR)=CNCDSW
      MFPDSWO=IPTR

      IPTR=IPTR+1
      CFPVSO(IPTR)=CNAL
      MFPALBO=IPTR

      IPTR=IPTR+1
      CFPVSO(IPTR)=CNEMIS
      MFPEMIO=IPTR

      IPTR=IPTR+1
      CFPVSO(IPTR)=CNSDOG
      MFPDEVO=IPTR

      IPTR=IPTR+1
      CFPVSO(IPTR)=CNVEG
      MFPVEGO=IPTR

      IPTR=IPTR+1
      CFPVSO(IPTR)=CNSR
      MFPGZ0O=IPTR

      IPTR=IPTR+1
      CFPVSO(IPTR)=CNACOT
      MFPANIO=IPTR

      IPTR=IPTR+1
      CFPVSO(IPTR)=CNDPAT
      MFPDIRO=IPTR

    ENDIF

    IF (NFPCLI >= 3) THEN
      IPTR=IPTR+1
      CFPVSO(IPTR)=CNIVEG
      MFPIVEGO=IPTR

      IPTR=IPTR+1
      CFPVSO(IPTR)=CNRSMIN
      MFPRSMINO=IPTR

      IPTR=IPTR+1
      CFPVSO(IPTR)=CNARG
      MFPARGO=IPTR

      IPTR=IPTR+1
      CFPVSO(IPTR)=CNSAB
      MFPSABO=IPTR

      IPTR=IPTR+1
      CFPVSO(IPTR)=CND2
      MFPD2O=IPTR

      IPTR=IPTR+1
      CFPVSO(IPTR)=CNLAI
      MFPLAIO=IPTR

      IPTR=IPTR+1
      CFPVSO(IPTR)=CNZ0H
      MFPZ0HO=IPTR

      IPTR=IPTR+1
      CFPVSO(IPTR)=CNBSR
      MFPBSRO=IPTR

      IPTR=IPTR+1
      CFPVSO(IPTR)=CNBAAL
      MFPBAALO=IPTR

      IF ( LVGSN ) THEN

        IPTR=IPTR+1
        CFPVSO(IPTR)=CNALS
        MFPALSO=IPTR

        IPTR=IPTR+1
        CFPVSO(IPTR)=CNALV
        MFPALVO=IPTR
 
      END IF
     
    ENDIF

  ENDIF

ENDIF

NFPVSO=IPTR


!*       4. OUTPUT GEOMETRY
!           ---------------

IPTR=IPTR+1
MFPGMO=IPTR
IF (LFPOSHOR) THEN
  IPTR=IPTR+1
  MFPGNXO=IPTR
  IPTR=IPTR+1
  MFPGNYO=IPTR
ENDIF

!*       5. TOTAL NUMBER OF FIELDS
!           ----------------------

NRFPOS=IPTR

!*       6. PRINT FINAL VALUES
!           ------------------

IF(LTRACEFP) THEN
  WRITE(UNIT=NULOUT,FMT='('' COMMON YOMRFPDS'')')
  WRITE(UNIT=NULOUT,FMT='('' NFPVSO = '',I2,'' NRFPOS = '',I2)')NFPVSO,NRFPOS
  WRITE(UNIT=NULOUT,  FMT='('' MFPFISO = '',I4,'' MFPLSMO = '',I4,&
     &'' MFPCSTO = '',I4,'' MFPDSTO = '',I4,'' MFPCSWO = '',I4,&
     &'' MFPSDO  = '',I4,/,'' MFPDSWO = '',I4,'' MFPALBO = '',I4,&
     &'' MFPEMIO = '',I4,'' MFPDEVO = '',I4,'' MFPVEGO = '',I4,&
     &'' MFPGZ0O = '',I4,/,'' MFPANIO = '',I4,'' MFPDIRO = '',I4,&
     &'' MFPIVEGO= '',I4,''MFPRSMINO= '',I4,'' MFPARGO = '',I4,&
     &'' MFPSABO = '',I4,/,'' MFPD2O  = '',I4,'' MFPLAIO = '',I4,&
     &'' MFPZ0HO = '',I4,'' MFPBSRO = '',I4,'' MFPBAALO= '',I4,/,&
     &'' MFPALSO = '',I4,'' MFPALVO = '',I4,'' MFPGMO  = '',I4,&
     &'' MFPGNXO = '',I4,'' MFPGNYO = '',I4)')&
     &MFPFISO,MFPLSMO,MFPCSTO,MFPDSTO,MFPCSWO,MFPSDO,MFPDSWO,MFPALBO,&
     &MFPEMIO,MFPDEVO,MFPVEGO,MFPGZ0O,MFPANIO,MFPDIRO,MFPIVEGO,&
     &MFPRSMINO,MFPARGO,MFPSABO,MFPD2O,MFPLAIO,MFPZ0HO,MFPBSRO,&
     &MFPBAALO,MFPALSO,MFPALVO,MFPGMO,MFPGNXO,MFPGNYO
  IF (NFPVSO > 0) THEN
    WRITE(UNIT=NULOUT,FMT='('' (JF CFPVSO)'')')
    WRITE(UNIT=NULOUT,FMT='(6('' ('',I2,1X,A16,'')''))')&
     &(JF, CFPVSO(JF), JF=1, NFPVSO)
  ENDIF
ENDIF

RETURN
END SUBROUTINE SURFPDS
