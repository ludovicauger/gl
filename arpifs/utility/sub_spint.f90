      SUBROUTINE SUB_SPINT(PSPEC,KDIM,KSMAXI,KSMAXO)

!**** *SUB_SPINT* - simple spectral interpolator

!     Purpose. "Interpolate" from low to high resolution by filling the
!     --------  rest of the spectrum with zeros

!**   Interface.
!     ----------
!        *CALL* *SUB_SPINT(PSPEC,KDIM,KSMAXI,KSMAXO)*

!        Explicit arguments : PSPEC - spectral array
!        -------------------- KDIM  - dimension of PSPEC
!                             KSMAXI - input resolution
!                             KSMAXO - output resolution

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        M.Hamrud  *ECMWF* (copied from expernal program spint)

!     Modifications.
!     --------------
!        Original : 98-08-01

      INTEGER,INTENT(IN) :: KDIM,KSMAXI,KSMAXO
      REAL,INTENT(INOUT) :: PSPEC(KDIM)

      REAL ZSPECI((KSMAXI+1)*(KSMAXI+2))
      INTEGER IASM0I(0:KSMAXI)
      INTEGER IASM0O(0:KSMAXO)
!     ------------------------------------------------------------------

!*    1.    FILL WITH ZEROS
!           ---------------

      ISPECI=(KSMAXI+1)*(KSMAXI+2)/2
      ISPEC2I=ISPECI*2
      ISPECO=(KSMAXO+1)*(KSMAXO+2)/2
      ISPEC2O=ISPECO*2
      IPOS = 1
      DO JM=0,KSMAXI
        IASM0I(JM) = IPOS
        IPOS = IPOS+(KSMAXI-JM+1)*2
      ENDDO
      IPOS = 1
      DO JM=0,KSMAXO
        IASM0O(JM) = IPOS
        IPOS = IPOS+(KSMAXO-JM+1)*2
      ENDDO
      ZSPECI(:)=PSPEC(1:ISPEC2I)
      PSPEC(:)=0.0
      ISMAX=MIN(KSMAXI,KSMAXO)
      DO JM=0,ISMAX
        DO JI=1,2
          DO JN=JM,ISMAX
            ISEI=IASM0I(JM)+(JN-JM)*2+JI-1
            ISEO=IASM0O(JM)+(JN-JM)*2+JI-1
            PSPEC(ISEO)=ZSPECI(ISEI)
          ENDDO
        ENDDO
      ENDDO
      
      RETURN
      END
