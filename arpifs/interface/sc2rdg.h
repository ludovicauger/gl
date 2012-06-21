      SUBROUTINE SC2RDG(KPROMA,KPCT,KFIELDS,KIOGP,KDGSA,
     &                  PGPBUF,KBLEN,KSTAGPB,KJUMP,LDIO,
     &                  KSTA,KEND,KPACK,KEXPB,PGP)
#ifdef DOC

!**** *SC2RDG* - Read in gridpoint array from work file

!     Purpose.  Read in gridpoint array from
!     --------  workfile or alternativly copy from grid-point buffer.

!**   Interface.
!     ----------
!        *CALL* *SC2RDG(...)

!        Explicit arguments :  KPROMA  - dimensioning  
!        --------------------  KPCT    - packet number  
!                              KFIELDS - number of fields
!                              KIOGP   - I/O unit for workfile
!                              KDGSA   - "firsts" latitude
!                              PGPBUF  - grid-point buffer
!                              KBLEN   - length of PGPBUF
!                              KSTAGPB - start adress in buf.
!                              KJUMP   - points to first column
!                                        processed by this call
!                              LDIO    - .TRUE. if IO scheme 
!                              KSTA    - starting point in pct
!                              KEND    - end point in pct     
!                              KPACK   - packing factor       
!                              KEXPB   - number of bits for exponent
!                                        in packed data
!                              PGP     - output array   

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals. MIOREAD - read routine from MIO package
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        MIO documentation

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-08-01
!     ------------------------------------------------------------------
#endif

      USE YOMDIM   , ONLY : NPROMA

      IMPLICIT LOGICAL (L)

      INTEGER,INTENT(IN)  :: KPROMA,KPCT,KFIELDS,KIOGP,KDGSA,KJUMP
      REAL   ,INTENT(IN)  :: PGPBUF(:)
      INTEGER,INTENT(IN)  :: KBLEN,KSTAGPB,KSTA,KEND,KPACK,KEXPB
      LOGICAL,INTENT(IN)  :: LDIO
      REAL   ,INTENT(OUT) :: PGP(KPROMA,KFIELDS)
      END SUBROUTINE SC2RDG
