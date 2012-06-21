      SUBROUTINE FPINTDYN(KFIELDS,KFLDOFF,KGPST,KGPEND,PROW,PW,PBUF,
     & KL0,KFLDROW,KFPROMA,KFLDBUF,KFLDSIZB,KBOX,KW,LD3D,CD3,CD2,KDER)


      USE YOMAFN   , ONLY : CNSU3

#ifdef DOC

!**** *FPINTDYN*  - FULL-POS horizontal interpolations of dynamic fields

!     PURPOSE.
!     --------
!        Performs horizontal interpolations or buffer transfers.

!**   INTERFACE.
!     ----------
!       *CALL* *FPINTDYN*

!        EXPLICIT ARGUMENTS
!        --------------------

!        INPUT:
!         KFIELDS  : number of fields to treat
!         KFLDOFF  : offset between two consecutive fields in input buffer
!         KGPST    : first output point in row.
!         KGPEND   : last output point in row.
!         PW       : weights for interpolations.
!         PBUF     : buffer which contain the fields to interpolate.
!         KL0      : indexes of the western points, from north to south :
!                    4 points (n³13,7,9,15) if KW=3 ;
!                    2 points (n³7,9) if KW=1
!         KFLDROW  : number of fields in row.
!         KFPROMA  : length of the output row.
!         KFLDBUF  : number of fields in input buffer
!         KFLDSIZB : dimension of a field in the buffer.
!         KBOX     : index of the subdomain each point belongs.
!                    Used for for pp. of stretched filtred derivatives.
!         KW       : Kind of computation :
!                    KW=3 : 12 points interpolations
!                    KW=1 : 4 points or nearest point interpolation
!         LD3D     : .TRUE. if the field is 3D ; else 2D
!         CD3      : name of 3D field
!         CD2      : name of 2D field
!         KDER     : Number of "boxes" for each field
!        OUTPUT:
!         PROW     : interpolated fields.

!        IMPLICIT ARGUMENTS
!        --------------------
!          See #include below. 

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      Calls FPINT12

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
!        Ryad El Khatib : 98-08-02 Interpolations only (no corrections)
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      INTEGER, INTENT(IN) :: KFIELDS, KFLDOFF, KGPST, KGPEND, KW
      INTEGER, INTENT(IN) :: KFLDROW, KFPROMA, KFLDBUF, KFLDSIZB
      INTEGER, INTENT(IN) :: KBOX(KFPROMA), KDER(KFIELDS)
      INTEGER, INTENT(IN) :: KL0(KFPROMA,KW+1)
      REAL,    INTENT(IN) :: PW(KFPROMA,4*KW), PBUF(KFLDSIZB*KFLDBUF)
      LOGICAL, INTENT(IN) :: LD3D(KFIELDS)
      CHARACTER, INTENT(IN) :: CD2*16(KFIELDS), CD3*12(KFIELDS)

      REAL,    INTENT(OUT) :: PROW(KFPROMA,KFLDROW)

!     LLMISS : .TRUE. for "missing point" esoteric option
!     LLMONO : .TRUE. for monotonic interpolations
!     LLMNMX : .TRUE. to replace interpolations by the search of the 
!              nearest point
!     LLMASK : logical mask : .TRUE. => no interpolation

      LOGICAL LLMISS(KFIELDS), LLMONO(KFIELDS)
      LOGICAL LLMNMX(KFIELDS), LLMASK(KFIELDS)

!     ------------------------------------------------------------------

!*       1. PREPARATIONS
!           ------------

!     Monotonic fields : 
      LLMONO(:)=.FALSE.

!     Search for fields with missing points : 
      LLMISS(:)=.FALSE.
      DO JFLD=1,KFIELDS
        IF (.NOT.LD3D(JFLD)) THEN
          IF (CD2(JFLD).EQ.CNSU3) THEN
!           Special case for ICAO jet :
            LLMISS(JFLD)=.TRUE.
          ENDIF
        ENDIF
      ENDDO

!     Any replacement by search of nearest point ?
      LLMNMX(:)=.FALSE.

!*       2. INTERPOLATIONS
!           --------------

!     Interpolate everything :
      LLMASK(:)=.FALSE.
      IF (KW.EQ.3) THEN
        CALL FPINT12(KFIELDS,KFLDROW,KGPST,KGPEND,KFPROMA,KFLDSIZB,
     &   KFLDBUF,KFLDOFF,KDER,LLMISS,LLMNMX,LLMONO,KBOX,KL0,PW,LLMASK,
     &   PBUF,PROW)
      ELSEIF(KW.EQ.1) THEN
        CALL FPINT4(KFIELDS,KFLDROW,KGPST,KGPEND,KFPROMA,KFLDSIZB,
     &   KFLDBUF,KFLDOFF,KDER,LLMISS,LLMNMX,KBOX,KL0,PW,LLMASK,PBUF,
     &   PROW)
      ELSE
        CALL ABOR1('FPINTDYN : INTERNAL ERROR ON KW')
      ENDIF

!     Set to zero remaining fields for security (useful ?)
      IF (KFLDROW.GT.KFIELDS) THEN
        PROW(KGPST:KGPEND,KFIELDS+1:KFLDROW)=0.
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FPINTDYN
