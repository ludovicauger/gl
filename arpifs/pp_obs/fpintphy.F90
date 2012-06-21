SUBROUTINE FPINTPHY(KFIELDS,KFLDOFF,KGPST,KGPEND,PROW,PWSTD,&
 &PWLSM,PBUF,KL0,KFLDROW,KFPROMA,KFLDBUF,KFLDSIZB,KW,LDCLI,LDNIL,&
 &LDONE,CDNAM)


#include "tsmbkind.h"

USE PARFPOS  , ONLY : JPOSFSU
USE YOMAFN   , ONLY : CNXX2T   ,CNXN2T   ,CNGFIS   ,CNSDOG   ,&
            &CNLSM    ,CNCLSP   ,CNCCP    ,CNCLSS   ,CNCCSF   ,&
            &CNXLSP   ,CNXCP    ,CNXLSS   ,CNXCSF   ,CNCTCC   ,&
            &CNXTCC   ,CNCC     ,CNXC     ,CNCCCC   ,CNXCCC   ,&
            &CNCHCC   ,CNXHCC   ,CNCMCC   ,CNXMCC   ,CNCLCC   ,&
            &CNXLCC   ,CNCTSP   ,CNCSSR   ,CNCSMR   ,CNXSSR   ,CNCSTR   ,&
            &CNXSTR   ,CNCTSR   ,CNXTSR   ,CNCTTR   ,CNXTTR   ,&
            &CNCSOC   ,CNCTHC   ,CNCSOP   ,CNCTOP   ,CNCSOD   ,&
            &CNCTHD   ,CNCSSH   ,CNCSLH   ,CNCLHE   ,CNCLHS   ,&
            &CNCE     ,CNCS     ,CNCQTO   ,CNCTO3   ,CNCTME   ,&
            &CNPCAAG  ,CNPCAPG  ,CNCTSOC  ,CNCTTHC  ,CNCCAPE  ,&
            &CNCMOCO  ,CNXCAPE  ,CNXMOCO  ,CNXCLPH  ,CNXGUST  ,&
            &CNXUGST  ,CNXVGST  ,CNPFSU   ,CNHV     ,CNCDUTP  ,&
            &CNCICE   ,CNCLI    ,TFP_FIS  ,CNXN2HU  ,CNXX2HU
USE YOMFPC   , ONLY : NFPINPHY
USE YOMSC2   , ONLY : NFPWIDE

#ifdef DOC                 

!**** *FPINTPHY*  - FULL-POS horizontal interpolations of physical fields

!     PURPOSE.
!     --------
!        Performs horizontal interpolations or buffer transfers.

!**   INTERFACE.
!     ----------
!       *CALL* *FPINTPHY*

!        EXPLICIT ARGUMENTS
!        --------------------
!        INPUT:
!         KFIELDS  : number of fields to treat
!         KFLDOFF  : offset between two consecutive fields in input buffer
!         KGPST    : first output point in row.
!         KGPEND   : last output point in row.
!         PWSTD    : weights for interpolations : standart
!         PWLSM    : weights for interpolations : with land-sea mask
!         PBUF     : buffer which contain the fields to interpolate.
!         KL0      : indexes of the western points, from north to south :
!                    4 points (n³13,7,9,15) if NFPWIDE=3 ;
!         KFLDROW  : number of fields in row.
!         KFPROMA  : length of the output row.
!         KFLDBUF  : number of fields in input buffer
!         KFLDSIZB : dimension of a field in the buffer.
!         KW       : Kind of computation :
!                    KW=3 : 12 points interpolations
!                    KW=1 : 4  points or nearest point interpolation
!                    KW=0 : no interpolations : just buffers transfers
!         LDCLI    : .T. if the field is overwritten by the climatology
!         LDNIL    : .T. if the field is not interpolatable
!         CDNAM   : name of the fields to treat

!        OUTPUT:
!         LDONE    : .T. if the field has been interpolated
!         PROW     : interpolated fields.


!        IMPLICIT ARGUMENTS
!        --------------------
!          None

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!       Calls FPINT12

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified by K. YESSAD (MARCH 1997):
!         - rewriting in a way more consistent with semi-Lagrangian code,
!           using array KL0, prior to parallelisation.
!         - parallelisation of FULL-POS.
!         - some cleaning.
!        Modified : 97-07-23 by Cristina Madeira (ISBA Fields in FULL-POS)
!        Modified : 97-10-06 by Adam Dziedzic (ISBA schema Douville Fields
!                                              in FULL-POS)
!        Modified : 97-12-16 by Dominique Giard (frozen deep soil water)
!        Modified : 98-09-03 by R. El Khatib (split to FPINT12/FPCLIPHY/FPCORPHY)
!        Modified : 99-04-19 by J.M. Piriou (Moon radiation)
!        Modified : 00-03-28 by R. El Khatib - Support for convection indexes and PBL diagnostics
!        Modified :  2000-03-01 by J. Boutahar:
!             - new treatment of the Lakes in Fullpos
!             - Search of the nearst point, instead of the interpolation.
!       R. El Khatib : 00-12-06 Monotonic interpolations for resistance to evapotranspiration
!       R. El Khatib : 00-12-18 Monotonic interpolations for interpolated roughness length
!       R. El Khatib : 01-05-04 Duration of total precipitations,HUn,HUx
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


INTEGER_M,   INTENT(IN) :: KFIELDS, KFLDOFF, KGPST, KGPEND, KW
INTEGER_M,   INTENT(IN) :: KFLDROW, KFPROMA, KFLDBUF, KFLDSIZB
INTEGER_M,   INTENT(IN) :: KL0(KFPROMA,NFPWIDE+1)
REAL_B,      INTENT(IN) :: PWSTD(KFPROMA,4*KW), PWLSM(KFPROMA,4*KW)
REAL_B,      INTENT(IN) :: PBUF(KFLDSIZB*KFLDBUF)
LOGICAL,   INTENT(IN) :: LDCLI(KFIELDS), LDNIL(KFIELDS)
CHARACTER, INTENT(IN) :: CDNAM(KFIELDS)*16

LOGICAL, INTENT(OUT) :: LDONE(KFIELDS)
REAL_B,    INTENT(OUT) :: PROW(KFPROMA,KFLDROW)

!     IDER   : Number of "boxes"  for each field (for "horizontal derivative")
!     LLMISS : .TRUE. for "missing point" esoteric option
!     LLMONO : .TRUE. for monotonic interpolations
!     LLMNMX : .TRUE. to replace interpolations by the search of the
!              nearest point
!     LLLSM  : logical mask to discrimin fields to be interpolated 
!              with land-sea mask-dependant weights from the others
!              .TRUE. to use land-sea mask
!     LLMASK : logical mask for the interpolations : TRUE. => no interpolation 

LOGICAL LLLSM(KFIELDS),  LLMASK(KFIELDS)
LOGICAL LLMNMX(KFIELDS), LLMISS(KFIELDS), LLMONO(KFIELDS)
INTEGER_M :: IBOX(KFPROMA), IDER(KFIELDS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JF
INTEGER_M :: IVARSU, JVAR


!     ------------------------------------------------------------------

!*       1. PREPARATIONS
!           ------------

!     No "derivatives" : 
IDER(:)=1
IBOX(:)=1

!     No fields with "missing values" :
LLMISS(:)=.FALSE.

!     Precipitations fields are monotonic : 
LLMONO(:)=.FALSE.
DO JF=1,KFIELDS
  IF (CDNAM(JF) == CNCLSP.OR.CDNAM(JF) == CNCCP .OR.&
   &CDNAM(JF) == CNCLSS.OR.CDNAM(JF) == CNCCSF.OR.&
   &CDNAM(JF) == CNCDUTP.OR.&
   &CDNAM(JF) == CNXLSP.OR.CDNAM(JF) == CNXCP .OR.&
   &CDNAM(JF) == CNXLSS.OR.CDNAM(JF) == CNXCSF) THEN
    LLMONO(JF)=.TRUE.
  ENDIF
ENDDO
! Resistance to evapotranspiration is monotonic : 
DO JF=1,KFIELDS
  IF (CDNAM(JF) == CNHV) THEN
    LLMONO(JF)=.TRUE.
  ENDIF
ENDDO
! Interpolated roughness length is monotonic :
DO JF=1,KFIELDS
  IF (CDNAM(JF) == 'INTSURFZ0.FOIS.G' .OR. &
   &CDNAM(JF) == 'INTSURFGZ0.THERM') THEN
    LLMONO(JF)=.TRUE.
  ENDIF
ENDDO

!     Option "nearest point" : 
LLMNMX(:)=(NFPINPHY == 0)
!     For temperature or moisture extrema (as well as the increments), always nearest point :
DO JF=1,KFIELDS
  IF (CDNAM(JF) == CNXX2T.OR.CDNAM(JF) == CNXN2T.OR.&
   &CDNAM(JF) =='SURFINCREMENT.TX'.OR.CDNAM(JF) =='SURFINCREMENT.TN'.OR.&
   &CDNAM(JF) =='SURFINCREMENT.HX'.OR.CDNAM(JF) =='SURFINCREMENT.HN'.OR.&
   &CDNAM(JF) == CNXX2HU.OR.CDNAM(JF) == CNXN2HU) THEN
    LLMNMX(JF)=.TRUE.
  ENDIF
ENDDO

!     Standart weights or land-sea mask-dependant weights :
LLLSM(:)=.TRUE.
DO JF=1,KFIELDS
  IVARSU=0
  DO JVAR=1,JPOSFSU
    IF (CDNAM(JF) == CNPFSU(JVAR)) THEN
      IVARSU=JVAR
      EXIT
    ENDIF
  ENDDO
  IF (CDNAM(JF) == CNGFIS.OR.CDNAM(JF) == CNSDOG.OR.&
   &CDNAM(JF) == CNPCAAG .OR. CDNAM(JF) == CNPCAPG .OR.&
   &CDNAM(JF) == CNLSM .OR.CDNAM(JF) == TFP_FIS%CLNAME) THEN
!           Orography ("output" or "interpolated"), Std. dev. of 
!           orography, Land-sea mask, Forecasted RMS of geopotential,
!           Analysed RMS of geopotential : 
    LLLSM(JF)=.FALSE.
  ELSEIF (CDNAM(JF) == CNCLSP.OR.CDNAM(JF) == CNCCP .OR.&
   &CDNAM(JF) == CNCLSS.OR.CDNAM(JF) == CNCCSF.OR.&
   &CDNAM(JF) == CNXLSP.OR.CDNAM(JF) == CNXCP .OR.&
   &CDNAM(JF) == CNXLSS.OR.CDNAM(JF) == CNXCSF) THEN
!            Precipitations : 
    LLLSM(JF)=.FALSE.
  ELSEIF (CDNAM(JF) == CNCTCC.OR.CDNAM(JF) == CNXTCC.OR.&
   &CDNAM(JF) == CNCDUTP.OR.&
   &CDNAM(JF) == CNCC.OR.CDNAM(JF) == CNXC.OR.&
   &CDNAM(JF) == CNCCCC.OR.CDNAM(JF) == CNXCCC.OR.&
   &CDNAM(JF) == CNCHCC.OR.CDNAM(JF) == CNXHCC.OR.&
   &CDNAM(JF) == CNCMCC.OR.CDNAM(JF) == CNXMCC.OR.&
   &CDNAM(JF) == CNCLCC.OR.CDNAM(JF) == CNXLCC) THEN
!            Cloudiness : 
    LLLSM(JF)=.FALSE.
  ELSEIF (CDNAM(JF) == CNCTSP) THEN
!            Tendency of surface pressure : 
    LLLSM(JF)=.FALSE.
  ELSEIF (CDNAM(JF) == CNCSSR.OR.CDNAM(JF) == CNXSSR.OR.&
   &CDNAM(JF) == CNCSTR.OR.CDNAM(JF) == CNXSTR.OR.&
   &CDNAM(JF) == CNCSMR.OR.&
   &CDNAM(JF) == CNCTSR.OR.CDNAM(JF) == CNXTSR.OR.&
   &CDNAM(JF) == CNCTTR.OR.CDNAM(JF) == CNXTTR.OR.&
   &CDNAM(JF) == CNCSOC.OR.CDNAM(JF) == CNCTHC.OR.&
   &CDNAM(JF) == CNCTSOC.OR.CDNAM(JF) == CNCTTHC.OR.&
   &CDNAM(JF) == CNCSOP.OR.CDNAM(JF) == CNCTOP.OR.&
   &CDNAM(JF) == CNCSOD.OR.CDNAM(JF) == CNCTHD) THEN
!            Radiations : 
    LLLSM(JF)=.FALSE.
  ELSEIF (CDNAM(JF) == CNCSSH.OR.CDNAM(JF) == CNCSLH.OR.&
   &CDNAM(JF) == CNCLHE.OR.CDNAM(JF) == CNCLHS) THEN
!            Heats : 
    LLLSM(JF)=.FALSE.
  ELSEIF (CDNAM(JF) == CNCCAPE .OR. CDNAM(JF) == CNCMOCO .OR. &
   &CDNAM(JF) == CNXCAPE .OR. CDNAM(JF) == CNXMOCO .OR. &
   &CDNAM(JF) == CNXCLPH .OR. CDNAM(JF) == CNXGUST .OR. &
   &CDNAM(JF) == CNXUGST .OR. CDNAM(JF) == CNXVGST ) THEN
!            Convection indexes and PBL diagnostics :
    LLLSM(JF)=.FALSE. 
  ELSEIF (CDNAM(JF) == CNCE  .OR.CDNAM(JF) == CNCS  .OR.&
   &CDNAM(JF) == CNCQTO.OR.CDNAM(JF) == CNCTO3.OR.&
   &CDNAM(JF) == CNCTME.OR.CDNAM(JF) == CNCICE.OR.&
   &CDNAM(JF) == CNCLI) THEN
!            Other atmospheric quantities : 
    LLLSM(JF)=.FALSE.
  ELSEIF (IVARSU > 0) THEN
!   Compute here !
  ENDIF
ENDDO


!*       2. INTERPOLATIONS
!           --------------

!*       2.1 INTERPOLATIONS WITH LAND-SEA MASK 

DO JF=1,KFIELDS
  LLMASK(JF)=(.NOT.LLLSM(JF)) .OR. LDCLI(JF) .OR. LDNIL(JF)
ENDDO
IF (KW == 3) THEN
  CALL FPINT12(KFIELDS,KFLDROW,KGPST,KGPEND,KFPROMA,KFLDSIZB,&
   &KFLDBUF,KFLDOFF,IDER,LLMISS,LLMNMX,LLMONO,IBOX,KL0,PWLSM,&
   &LLMASK,PBUF,PROW)
ELSEIF(KW == 1) THEN
  CALL FPINT4(KFIELDS,KFLDROW,KGPST,KGPEND,KFPROMA,KFLDSIZB,&
   &KFLDBUF,KFLDOFF,IDER,LLMISS,LLMNMX,IBOX,KL0,PWLSM,LLMASK,&
   &PBUF,PROW)
ELSE
  CALL ABOR1('FPINTPHY : INTERNAL ERROR ON KW')
ENDIF
!     Signal interpolation is done : 
DO JF=1,KFIELDS
  LDONE(JF)=.NOT.LLMASK(JF)
ENDDO

!*       2.2 INTERPOLATIONS WITHOUT LAND-SEA MASK

DO JF=1,KFIELDS
  LLMASK(JF)=LLLSM(JF) .OR. LDCLI(JF) .OR. LDNIL(JF)
ENDDO
IF (KW == 3) THEN
  CALL FPINT12(KFIELDS,KFLDROW,KGPST,KGPEND,KFPROMA,KFLDSIZB,&
   &KFLDBUF,KFLDOFF,IDER,LLMISS,LLMNMX,LLMONO,IBOX,KL0,PWSTD,&
   &LLMASK,PBUF,PROW)
ELSEIF(KW == 1) THEN
  CALL FPINT4(KFIELDS,KFLDROW,KGPST,KGPEND,KFPROMA,KFLDSIZB,&
   &KFLDBUF,KFLDOFF,IDER,LLMISS,LLMNMX,IBOX,KL0,PWSTD,LLMASK,&
   &PBUF,PROW)
ELSE
  CALL ABOR1('FPINTPHY : INTERNAL ERROR ON KW')
ENDIF
!     Signal interpolation is done :
DO JF=1,KFIELDS
  LDONE(JF)=LDONE(JF).OR.(.NOT.LLMASK(JF))
ENDDO

!*       2.3 CONTROLS

!     Set to zero remaining fields for security (useful ?)
IF (KFLDROW > KFIELDS) THEN
  PROW(KGPST:KGPEND,KFIELDS+1:KFLDROW)=_ZERO_
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE FPINTPHY
