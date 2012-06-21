      SUBROUTINE FPBIPER(KDLUN,KDLUX,KDGUN,KDGUX,KDLON,KDGL,KNUBI,KD1,
     &                   PGPBI,LDBIX,LDBIY)

#ifdef DOC

!****   *FPBIPER*  - Full-POS interface for double periodicisation 

!   purpose  :
!   --------
!     To bi-periodicise the post-processed fields, or just fill the extension zone 
!      with the mean value of C+I area

!**   INTERFACE.
!     ----------
!         *CALL*   *FPBIPER*(KDLUN,KDLUX,KDGUN,KDGUX,KDLON,KDGL,KNUBI,KD1,
!                            PGPBI,LDBIX,LDBIY) 

!        EXPLICIT ARGUMENTS
!        --------------------
!         KDLUN : lower bound for the x (or longitude) dimension of the gridpoint array
!         KDLUX : upper bound for the x (or longitude) dimension of  C U I.
!         KDGUN : lower bound for the y (or latitude) dimension of the gridpoint array
!         KDGUX : upper bound for the y (or latitude) dimension of  C U I.
!         KDLON : upper bound for the x (or longitude) dimension of the gridpoint array on C U I U E
!         KDGL  : upper bound for the y (or latitude) dimension of the gridpoint array on C U I U E
!         KNUBI : number of horizontal fields to doubly-periodicise.
!         KD1   : dimension of input/output array
!         PGPBI : input/output gridpoint array on C U I U E.
!         LDBIX : logical to periodicize or not in the x ( or longitude ) direction.
!         LDBIY : logical to periodicize  or not in the y ( or latitude ) direction.

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      ESPLIN  spline extension
!      ESMOOTH smoothing across to get isotropy.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 95-07-18
!        Modified : 95-12-28 R. El Khatib (Possibility to just fill E area 
!                                          with the mean value of C+I area
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

      INTEGER, INTENT(IN) ::    KDLUN, KDLUX, KDGUN, KDGUX, KDLON, KDGL
      INTEGER, INTENT(IN) ::    KNUBI, KD1
      LOGICAL, INTENT(IN) ::    LDBIX, LDBIY
      REAL,    INTENT(INOUT) :: PGPBI(KD1,KNUBI)

      REAL ZGPBI(KDLON,KNUBI,KDGL)


!*         1. PREPARE INPUT ARRAY
!             ------------------

      DO JNUBI=1,KNUBI
        ISTAE=0
        DO JGL=KDGUN,KDGUX
          DO JLON=KDLUN,KDLUX
            ZGPBI(JLON,JNUBI,JGL)=PGPBI(ISTAE+JLON-KDLUN+1,JNUBI)
          ENDDO
          ISTAE=ISTAE+KDLUX-KDLUN+1
        ENDDO
      ENDDO


!*         2. DOUBLY-PERIODICISE OR FILL EXTENSION ZONE
!             -----------------------------------------

      IF (LDBIX.AND.LDBIY) THEN

        ZALFA = 0.
        CALL ESPLIN(1,KDLON,1,KDGL,KDLUX,KDGUX,1,
     &              KDLON,1,KDGL,KNUBI,ZGPBI,ZALFA,LDBIX,LDBIY)
        CALL ESMOOTH(1,KDLON,1,KDGL,KDLUX,KDGUX,1,
     &               KDLON,1,KDGL,KNUBI,ZGPBI,LDBIX,LDBIY)

      ELSEIF (.NOT.LDBIX.AND..NOT.LDBIY) THEN
        DO  JNUBI=1,KNUBI
          ZSUM=0.
          DO  JI=1,(KDGUX-KDGUN+1)*(KDLUX-KDLUN+1)
            ZSUM=ZSUM+PGPBI(JI,JNUBI)
          ENDDO
          ZMEAN=ZSUM/REAL((KDGUX-KDGUN+1)*(KDLUX-KDLUN+1))
          DO JGL=1,KDGUN-1
            DO JLON=1,KDLON
              ZGPBI(JLON,JNUBI,JGL)=ZMEAN
            ENDDO
          ENDDO
          DO JGL=KDGUX+1,KDGL
            DO JLON=1,KDLON
              ZGPBI(JLON,JNUBI,JGL)=ZMEAN
            ENDDO
          ENDDO
          DO JLON=1,KDLUN-1
            DO JGL=KDGUN,KDGUX
              ZGPBI(JLON,JNUBI,JGL)=ZMEAN
            ENDDO
          ENDDO
          DO JLON=KDLUX+1,KDLON
            DO JGL=KDGUN,KDGUX
              ZGPBI(JLON,JNUBI,JGL)=ZMEAN
            ENDDO
          ENDDO
        ENDDO
      ELSE
        CALL ABOR1 ('INTERNAL ERROR IN FPBIPER')
      ENDIF

!*         3. RE-ARRANGE OUTPUT ARRAY
!             -----------------------

      ISTAR=0
      ISTAR=ISTAR+KDLON
      ISTAE=0

      DO JNUBI=1,KNUBI
        ISTAE=0
        DO JGL=1,KDGL
          DO JLON=1,KDLON
            PGPBI(ISTAE+JLON,JNUBI)=ZGPBI(JLON,JNUBI,JGL)
          ENDDO
          ISTAE=ISTAE+KDLON
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE FPBIPER


