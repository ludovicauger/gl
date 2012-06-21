      SUBROUTINE FPINTPHY(KFIELDS,KFLDOFF,KGPST,KGPEND,PROW,PWSTD,
     & PWLSM,PBUF,KL0,KFLDROW,KFPROMA,KFLDBUF,KFLDSIZB,KW,LDCLI,LDNIL,
     & LDONE,CDNAM)


      USE YOMAFN   , ONLY : CNXX2T   ,CNXN2T   ,CNGFIS   ,CNSDOG   ,
     &            CNLSM    ,CNCLSP   ,CNCCP    ,CNCLSS   ,CNCCSF   ,
     &            CNXLSP   ,CNXCP    ,CNXLSS   ,CNXCSF   ,CNCTCC   ,
     &            CNXTCC   ,CNCC     ,CNXC     ,CNCCCC   ,CNXCCC   ,
     &            CNCHCC   ,CNXHCC   ,CNCMCC   ,CNXMCC	 ,CNCLCC   ,
     &            CNXLCC   ,CNXUBL   ,CNXVBL   ,CNXTBL   ,CNXQBL   ,
     &            CNXGBL   ,CNCTSP   ,CNCSSR   ,CNXSSR	 ,CNCSTR   ,
     &            CNXSTR   ,CNCTSR   ,CNXTSR   ,CNCTTR   ,CNXTTR   ,
     &            CNCSOC   ,CNCTHC   ,CNCSOP   ,CNCTOP	 ,CNCSOD   ,
     &            CNCTHD   ,CNCSSH   ,CNCSLH   ,CNCLHE   ,CNCLHS   ,
     &            CNCE     ,CNCS     ,CNCQTO   ,CNCTO3   ,CNCTME   ,
     &            CNCICE   ,CNCLI    ,CNFIS 
			   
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
!                    4 points (n³13,7,9,15) if KW=3 ;
!                    2 points (n³7,9) if KW=1 
!                    start adress 0 if KW=0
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
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      INTEGER,   INTENT(IN) :: KFIELDS, KFLDOFF, KGPST, KGPEND, KW
      INTEGER,   INTENT(IN) :: KFLDROW, KFPROMA, KFLDBUF, KFLDSIZB
      INTEGER,   INTENT(IN) :: KL0(KFPROMA,KW+1)
      REAL,      INTENT(IN) :: PWSTD(KFPROMA,4*KW), PWLSM(KFPROMA,4*KW)
      REAL,      INTENT(IN) :: PBUF(KFLDSIZB*KFLDBUF)
      LOGICAL,   INTENT(IN) :: LDCLI(KFIELDS), LDNIL(KFIELDS)
      CHARACTER, INTENT(IN) :: CDNAM*16(KFIELDS)

      LOGICAL, INTENT(OUT) :: LDONE(KFIELDS)
      REAL,    INTENT(OUT) :: PROW(KFPROMA,KFLDROW)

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
      INTEGER IBOX(KFPROMA), IDER(KFIELDS)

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
        IF (CDNAM(JF).EQ.CNCLSP.OR.CDNAM(JF).EQ.CNCCP .OR.
     &      CDNAM(JF).EQ.CNCLSS.OR.CDNAM(JF).EQ.CNCCSF.OR.
     &      CDNAM(JF).EQ.CNXLSP.OR.CDNAM(JF).EQ.CNXCP .OR.
     &      CDNAM(JF).EQ.CNXLSS.OR.CDNAM(JF).EQ.CNXCSF) THEN
          LLMONO(JF)=.TRUE.
        ENDIF
      ENDDO

!     For temperature extrema, do not interpolate : 
      LLMNMX(:)=.FALSE.
      DO JF=1,KFIELDS
        IF (CDNAM(JF).EQ.CNXX2T.OR.CDNAM(JF).EQ.CNXN2T) THEN
          LLMNMX(JF)=.TRUE.
        ENDIF
      ENDDO

!     Standart weights or land-sea mask-dependant weights :
        LLLSM(:)=.TRUE.
        DO JF=1,KFIELDS
          IF (CDNAM(JF).EQ.CNGFIS.OR.CDNAM(JF).EQ.CNSDOG.OR.
     &        CDNAM(JF).EQ.CNLSM .OR.CDNAM(JF).EQ.CNFIS) THEN
!           Orography ("output" or "interpolated"), Std. dev. of 
!           orography, Land-sea mask : 
            LLLSM(JF)=.FALSE.
          ELSEIF (CDNAM(JF).EQ.CNCLSP.OR.CDNAM(JF).EQ.CNCCP .OR.
     &            CDNAM(JF).EQ.CNCLSS.OR.CDNAM(JF).EQ.CNCCSF.OR.
     &            CDNAM(JF).EQ.CNXLSP.OR.CDNAM(JF).EQ.CNXCP .OR.
     &            CDNAM(JF).EQ.CNXLSS.OR.CDNAM(JF).EQ.CNXCSF) THEN
!            Precipitations : 
            LLLSM(JF)=.FALSE.
          ELSEIF (CDNAM(JF).EQ.CNCTCC.OR.CDNAM(JF).EQ.CNXTCC.OR.
     &            CDNAM(JF).EQ.CNCC.OR.CDNAM(JF).EQ.CNXC.OR.
     &            CDNAM(JF).EQ.CNCCCC.OR.CDNAM(JF).EQ.CNXCCC.OR.
     &            CDNAM(JF).EQ.CNCHCC.OR.CDNAM(JF).EQ.CNXHCC.OR.
     &            CDNAM(JF).EQ.CNCMCC.OR.CDNAM(JF).EQ.CNXMCC.OR.
     &            CDNAM(JF).EQ.CNCLCC.OR.CDNAM(JF).EQ.CNXLCC) THEN
!            Cloudiness : 
            LLLSM(JF)=.FALSE.
          ELSEIF (CDNAM(JF).EQ.CNXUBL.OR.CDNAM(JF).EQ.CNXVBL.OR.
     &            CDNAM(JF).EQ.CNXTBL.OR.CDNAM(JF).EQ.CNXQBL.OR.
     &            CDNAM(JF).EQ.CNXGBL.OR.CDNAM(JF).EQ.CNCTSP) THEN
!            Bottom level variables : 
            LLLSM(JF)=.FALSE.
          ELSEIF (CDNAM(JF).EQ.CNCSSR.OR.CDNAM(JF).EQ.CNXSSR.OR.
     &            CDNAM(JF).EQ.CNCSTR.OR.CDNAM(JF).EQ.CNXSTR.OR.
     &            CDNAM(JF).EQ.CNCTSR.OR.CDNAM(JF).EQ.CNXTSR.OR.
     &            CDNAM(JF).EQ.CNCTTR.OR.CDNAM(JF).EQ.CNXTTR.OR.
     &            CDNAM(JF).EQ.CNCSOC.OR.CDNAM(JF).EQ.CNCTHC.OR.
     &            CDNAM(JF).EQ.CNCSOP.OR.CDNAM(JF).EQ.CNCTOP.OR.
     &            CDNAM(JF).EQ.CNCSOD.OR.CDNAM(JF).EQ.CNCTHD) THEN
!            Radiations : 
            LLLSM(JF)=.FALSE.
          ELSEIF (CDNAM(JF).EQ.CNCSSH.OR.CDNAM(JF).EQ.CNCSLH.OR.
     &            CDNAM(JF).EQ.CNCLHE.OR.CDNAM(JF).EQ.CNCLHS) THEN
!            Heats : 
            LLLSM(JF)=.FALSE.
          ELSEIF (CDNAM(JF).EQ.CNCE  .OR.CDNAM(JF).EQ.CNCS  .OR.
     &            CDNAM(JF).EQ.CNCQTO.OR.CDNAM(JF).EQ.CNCTO3.OR.
     &            CDNAM(JF).EQ.CNCTME.OR.CDNAM(JF).EQ.CNCICE.OR.
     &            CDNAM(JF).EQ.CNCLI) THEN
!            Other atmospheric quantities : 
            LLLSM(JF)=.FALSE.
          ENDIF
        ENDDO


!*       2. INTERPOLATIONS
!           --------------

!*       2.1 INTERPOLATIONS WITH LAND-SEA MASK 

      DO JF=1,KFIELDS
        LLMASK(JF)=(.NOT.LLLSM(JF)) .OR. LDCLI(JF) .OR. LDNIL(JF)
      ENDDO
      IF (KW.EQ.3) THEN
        CALL FPINT12(KFIELDS,KFLDROW,KGPST,KGPEND,KFPROMA,KFLDSIZB,
     &   KFLDBUF,KFLDOFF,IDER,LLMISS,LLMNMX,LLMONO,IBOX,KL0,PWLSM,
     &   LLMASK,PBUF,PROW)
      ELSEIF(KW.EQ.1) THEN
        CALL FPINT4(KFIELDS,KFLDROW,KGPST,KGPEND,KFPROMA,KFLDSIZB,
     &   KFLDBUF,KFLDOFF,IDER,LLMISS,LLMNMX,IBOX,KL0,PWLSM,LLMASK,
     &   PBUF,PROW)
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
      IF (KW.EQ.3) THEN
        CALL FPINT12(KFIELDS,KFLDROW,KGPST,KGPEND,KFPROMA,KFLDSIZB,
     &   KFLDBUF,KFLDOFF,IDER,LLMISS,LLMNMX,LLMONO,IBOX,KL0,PWSTD,
     &   LLMASK,PBUF,PROW)
      ELSEIF(KW.EQ.1) THEN
        CALL FPINT4(KFIELDS,KFLDROW,KGPST,KGPEND,KFPROMA,KFLDSIZB,
     &   KFLDBUF,KFLDOFF,IDER,LLMISS,LLMNMX,IBOX,KL0,PWLSM,LLMASK,
     &   PBUF,PROW)
      ELSE
        CALL ABOR1('FPINTPHY : INTERNAL ERROR ON KW')
      ENDIF
!     Signal interpolation is done :
      DO JF=1,KFIELDS
        LDONE(JF)=LDONE(JF).OR.(.NOT.LLMASK(JF))
      ENDDO

!*       2.3 CONTROLS

!     Set to zero remaining fields for security (useful ?)
      IF (KFLDROW.GT.KFIELDS) THEN
        PROW(KGPST:KGPEND,KFIELDS+1:KFLDROW)=0.
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FPINTPHY
