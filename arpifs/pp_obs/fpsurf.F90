SUBROUTINE FPSURF(KST,KEND,KFPROMA,PROW,KFIELDS,KFLDROW,PCLI,KCLI,&
 &KFLDOFF,PWSTD,PWLSM,PWSTDP,PBUF,KL0,KICLAC,KFLDBUF,KFLDSIZB,KWP,KW)


#include "tsmbkind.h"

USE PTRFPB2  , ONLY : MATS0    ,MAHS0    ,MATSI    ,MAFIS    ,&
            &MASDO    ,MADOU    ,MADOV    ,MAACT
USE YOMAFN   , ONLY : CNFIS    ,CNST     ,CNRDST   ,CNSDOG   ,CNLSM   ,&
            &CNPSRHU ,CNPADOU  ,CNPADOV
USE YOMFPC   , ONLY : NFPCLI   ,RFPMXZ   ,NFPINPHY
USE YOMFPG   , ONLY : LFPOSHOR
USE YOMRFPDS , ONLY : MFPFISO  ,MFPGMO   ,MFPGNXO  ,MFPGNYO
USE YOMLUN   , ONLY : NULOUT
USE YOMSC2   , ONLY : NFPWIDE

#ifdef DOC

!**** *FPSURF*  - Full- POS interpolation of fields in auxilary buffer

!     PURPOSE.
!     --------
!        To interpolate the fields that are necessary, prior to 
!        the interpolation of the user-requested fields.

!**   INTERFACE.
!     ----------
!       *CALL* *FPSURF*

!        EXPLICIT ARGUMENTS
!        --------------------

!        INPUT:
!         KST     : first output point in row
!         KEND    : last output point in row
!         KFPROMA : length of the row
!         KFIELDS : number of fields to treat in auxilary row
!         KFLDROW : total number of fields in auxilary row
!         PCLI    : climatology fields row
!         KCLI    : number of fields in climatology row
!         KFLDOFF : offset between two consecutive fields in input buffer
!         PWSTD   : weights for interpolations : standart for dyn. fields
!         PWSTDP  : weights for interpolations : standart for physical fields
!         PWLSM   : weights for interpolations : with land-sea mask
!         PBUF    : buffer which contain the fields to interpolate.
!         KL0     : indexes of the western points, from north to south :
!                  4 points (n°13,7,9,15) if NFPWIDE=3 ;
!                  start adress 0 in buffer if NFPWIDE=0
!         KFLDBUF : number of fields in input buffer
!         KFLDSIZB: dimension of a field in the buffer.
!         KWP,KW  : Kind of computation (KWP = physical fields, KW = dyn. fields)
!                   KW=3 : 12 points interpolations
!                   KW=1 : 4  points or nearest point interpolation
!                   KW=0 : no interpolations : just buffers transfers
!        OUTPUT:
!         PROW   : output auxilary fields.


!        IMPLICIT ARGUMENTS
!        --------------------
!          PTRFPB2

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      Calls FPINT12.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified by K. YESSAD (MARCH 1997): parallelisation of FULL-POS.
!        Modified : 97-07-29 Cristina Madeira (ZSCAL layout)
!        Modified : 98-03-18 R. El Khatib (Interpolated orography MAFIS)
!        Modified : 98-03-18 R. El Khatib new FPINT12 etc
!        Modified : 99-08-27 R. El Khatib case bilinear int.
!        Modified : 00-03-28 R. El Khatib No hard-coded names
!        Modified : 2000-03-01 J.Boutahar  new treatment of the Lakes in Fullpos
!        Modified : 2000-03-01 R. El Khatib - Add FPNILPHY for future use
!     ----------------------------------------------------------------------------
#endif


IMPLICIT NONE


INTEGER_M, INTENT(IN) :: KST, KEND, KFPROMA, KFIELDS, KFLDROW, KCLI
INTEGER_M, INTENT(IN) :: KFLDOFF, KFLDBUF, KFLDSIZB, KW, KWP
INTEGER_M, INTENT(IN) :: KL0(KFPROMA,NFPWIDE+1)
INTEGER_M, INTENT(IN) :: KICLAC(KFPROMA)
REAL_B,    INTENT(IN) :: PWLSM(KFPROMA,4*KWP), PWSTDP(KFPROMA,4*KWP)
REAL_B,    INTENT(IN) :: PCLI(KFPROMA,KCLI), PWSTD(KFPROMA,4*KW)
REAL_B,    INTENT(IN) :: PBUF(KFLDSIZB*KFLDBUF)

REAL_B, INTENT(OUT) :: PROW(KFPROMA,KFLDROW)


CHARACTER*16 CLNAME(KFIELDS)
CHARACTER*12 CLNAM3(KFIELDS)
CHARACTER*1 CLCONF
LOGICAL LLCLI(KFIELDS), LLNIL(KFIELDS), LLINT(KFIELDS)
LOGICAL LL3D(KFIELDS)
INTEGER_M :: IHINTS(KFIELDS)
REAL_B :: ZNORDM(KFPROMA),ZNORDL(KFPROMA),Z1SGM2(KFPROMA)

REAL_B :: ZDUMM(KFPROMA,1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDUMM, JFLD, JFP

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLDUMM

!     LOCAL REAL SCALARS
REAL_B :: ZDIFMAX


!     ------------------------------------------------------------------

!*       1. COMPUTE DESCRIPTORS
!           -------------------

CLNAME(:)=' '
IF (MAFIS > 0) THEN
!       Interpolated orography
  CLNAME(MAFIS)=CNFIS
ENDIF
IF (MATS0 > 0) THEN
!       Surface temperature
  CLNAME(MATS0)=CNST
ENDIF
IF (MATSI > 0) THEN
!       Interpolated surface temperature
  CLNAME(MATSI)=CNRDST
ENDIF
IF (MAHS0 > 0) THEN
!       Relative surface moisture
  CLNAME(MAHS0)=CNPSRHU
ENDIF
IF (MASDO > 0) THEN
!       Standard deviation of orography (times g)
  CLNAME(MASDO)=CNSDOG
ENDIF
IF (MADOU > 0) THEN
!       First component of vector anisotropy
  CLNAME(MADOU)=CNPADOU
ENDIF
IF (MADOV > 0) THEN
!       Second component of vector anisotropy
  CLNAME(MADOV)=CNPADOV
ENDIF
IF (MAACT > 0) THEN
!       Land-sea mask
  CLNAME(MAACT)=CNLSM
ENDIF

LLCLI (:)=.FALSE.
LLNIL (:)=.FALSE.
LLINT (:)=.FALSE.
IHINTS(:)=0


!*       2. CONSTANT FIELDS
!           ---------------

!     Overwrite constant fields with climatology :
IF (NFPCLI > 0) THEN
  CALL FPCLIPHY(KFIELDS,KST,KEND,PROW,KFLDROW,KFPROMA,LLCLI,PCLI,KCLI,CLNAME)
ENDIF


!*       3. PRONOSTIC FIELDS
!           ----------------

IF (LFPOSHOR) THEN
!           Compute fields that cannot be interpolated : 
  CALL FPNILPHY(KFIELDS,KST,KEND,PROW,KFLDROW,KFPROMA,LLNIL,&
   &PROW,KFLDROW,CLNAME,NFPINPHY)
! Interpolations :
! Interpolated orography is treated like a dynamical field, using the trick
! of non-interpolatable fields :
  IF (MAFIS > 0) THEN
    LLINT(:)=.TRUE.
    LLINT(MAFIS)=.FALSE.
    CALL FPINTPHY(KFIELDS,KFLDOFF,KST,KEND,PROW,PWSTD,PWSTD,PBUF,KL0,&
     &KFLDROW,KFPROMA,KFLDBUF,KFLDSIZB,KW,LLCLI,LLINT,LLNIL,CLNAME)
    LLINT(:)=.FALSE.
  ENDIF
! Physical fields :
  CALL FPINTPHY(KFIELDS,KFLDOFF,KST,KEND,PROW,PWSTDP,PWLSM,PBUF,&
   &KL0,KFLDROW,KFPROMA,KFLDBUF,KFLDSIZB,KWP,LLCLI,LLNIL,LLINT,&
   &CLNAME)
ELSE
! Sampling :
  CALL FPSAMPL(KFIELDS,KFLDROW,KST,KEND,KFPROMA,KFLDSIZB,KFLDOFF,&
   &KFLDBUF,PBUF,PROW,PWSTDP,KL0,KWP,LLCLI,LLINT)
ENDIF

!     Check that all fields have been computed once and only once :
DO JFLD=1,KFIELDS
  IF (LLCLI(JFLD)) THEN
    IHINTS(JFLD)=IHINTS(JFLD)+1
  ENDIF
  IF (LLNIL(JFLD)) THEN
    IHINTS(JFLD)=IHINTS(JFLD)+1
  ENDIF
  IF (LLINT(JFLD)) THEN
    IHINTS(JFLD)=IHINTS(JFLD)+1
  ENDIF
ENDDO
DO JFLD=1,KFIELDS
  IF (IHINTS(JFLD) /= 1) THEN
    CALL ABOR1('FPSURF : INTERNAL ERROR ON IHINTS')
  ENDIF
ENDDO



!*    4. CORRECTIONS
!        -----------

IDUMM=1
LLDUMM=.FALSE.
IF (LFPOSHOR.OR.NFPCLI > 0) THEN
  CALL FPCORPHY(KST,KEND,KFPROMA,KFIELDS,KFLDROW,PROW,IDUMM,&
   &ZDUMM,KICLAC,KCLI,PCLI,CLNAME,LLDUMM)
ENDIF

!*    5. GO TO OUTPUT GEOMETRY
!        ---------------------

IF (LFPOSHOR) THEN
  CLCONF='P'
  LL3D(:)=.FALSE.
  IF (MFPGMO > 0) THEN
    DO JFP=KST,KEND
      Z1SGM2(JFP)=_ONE_/(PCLI(JFP,MFPGMO)**2)
    ENDDO
  ENDIF
  IF (MFPGNXO > 0.AND.MFPGNYO > 0) THEN
    DO JFP=KST,KEND
      ZNORDM(JFP)=PCLI(JFP,MFPGNYO)
      ZNORDL(JFP)=PCLI(JFP,MFPGNXO)
    ENDDO
  ENDIF
  CALL FPGEO(KST,KEND,KFPROMA,ZNORDL,ZNORDM,Z1SGM2,&
   &KFIELDS,PROW,KFLDROW,CLCONF,LL3D,CLNAME,CLNAM3)
ENDIF

!*    6. TEST OUTPUT OROGRAPHY VS. INTERPOLATED OROGRAPHY
!        ------------------------------------------------

IF (MAFIS > 0.AND.MFPFISO > 0) THEN
  ZDIFMAX=_ZERO_
  DO JFP=KST,KEND
    ZDIFMAX=MAX(ZDIFMAX,ABS(PCLI(JFP,MFPFISO)-PROW(JFP,MAFIS)))
  ENDDO
  IF (ZDIFMAX > RFPMXZ) THEN
    WRITE (NULOUT,FMT='(&
     &'' MAX. DIFFERENCE ENCOUNTERED '',&
     &''BETWEEN TARGET AND INTERPOLATED OROGRAPHIES :  '',&
     &F9.2, '' J/kg '')') ZDIFMAX
    WRITE (NULOUT,FMT='('' ALLOWED DIFFERENCE : '',&
     &F9.2,'' J/kg '')') RFPMXZ
    WRITE (NULOUT,FMT='(&
     &'' TOO MUCH DIFFERENCE >> RERUN CONFIGURATION 923 '',&
     &''OR INCREASE RFPMXZ IN NAMELIST NAMFPC '')')
    CALL ABOR1(' FPSURF: TARGET AND INTERPOLATED OROGRAPHIES MISMATCH ')
  ENDIF
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE FPSURF
