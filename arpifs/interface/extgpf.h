      SUBROUTINE EXTGPF(KFIELDS,KGP,KIOGP,KIOBFGP,KBLIOGP,LDIOGP,
     &                  PGPBUF,KLENGPB,KSTAGPB,KFLDPTP,KSTAF,
     &                  KPCKF,KEXPB,PREAL)

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NPROMA
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR
      USE YOMCT0   , ONLY : LRPOLE   ,LELAM
      USE YOMGEM   , ONLY : NLOEN

#ifdef DOC

!**** *EXTGPF*  - extracts 2-D fields from gridpoint file

!     Purpose.
!     --------
!     Write out the model level fileds of the model
!     gridpoint buffer. Performs a transpose from ordering by the
!     NPROMA based packets used in the gridpoint calculations
!     to an ordering by fields. The result is in the form of an
!     array PREAL dimensioned PREAL(NDLON*(NDGL+2),KFIELDS) containing
!     the extracted fields stored from the north pole to the south
!     (including the poles) stored in a compact way taking into
!     account the reduced grid. The result is suitable for being
!     fed directly to the output routines (FAIENC) or grib packing
!     routines (GRIBEX)

!**   Interface.
!     ----------
!        *CALL* *WRMLPP(CDCONF)

!        Explicit arguments :     CDCONF - configuration of call
!        --------------------

!        KFIELDS   - number of fields to be extracted from wrk file
!        KGP       - number of fields in wrk file
!        KIOGP     - MIO file reference number
!        KIOBFGP   - number of buffers for IO
!        KBLIOGP   - buffer length for IO
!        LDIOGP    - .TRUE. for real IO
!        PGPBUF    - memory buffer ( used in case of no real IO)
!        KLENGPB   - lenght of memory buffer
!        KSTAGPB   - start adresses in memory buffer
!        KFLDPTP   - array of field pointers for extraction
!        KSTAF     - first field to be extracted
!        KPCKF     - packing factor
!        KEXPB     - number of bits used for exponent when packing
!        PREAL     - extracted fields (output)

!        Implicit arguments :      None
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------


!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS


!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-10-01
!        M.Hamrud : 95-10-15 Interface block
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

      INTEGER,INTENT(IN)  :: KFIELDS,KGP,KIOGP,KIOBFGP,KBLIOGP
      LOGICAL,INTENT(IN)  :: LDIOGP
      INTEGER,INTENT(IN)  :: KLENGPB,KSTAF,KPCKF,KEXPB
      INTEGER,INTENT(IN)  :: KSTAGPB(NDGSA:NSLBR),KFLDPTP(KGP)
      REAL   ,INTENT(IN)  :: PGPBUF(:)
      REAL   ,INTENT(OUT) :: PREAL(NDLON*(NDGL+2),KFIELDS)

      END SUBROUTINE EXTGPF
