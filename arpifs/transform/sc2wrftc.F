      SUBROUTINE SC2WRFTC(LDIO,KGL1,KGL2,KFIELDS,KSTRIDE,KLENGPB,KLENB
     &                   ,KIOFOU,KSTAB,PGA,PGPB)

      USE YOMDIM   , ONLY : NDGSA    ,NDGEN    ,NPROMA
      USE YOMGEM   , ONLY : NMENTC
      USE YOMSC2   , ONLY : NSTABUF

#ifdef DOC

!**** *SC2WRFTC* - write out Fourier data of transmission coefficients 
!                  necessary for simplified
!                  physics after direct Fourier transform.

!     Purpose.  Write out Fourier data after direct Fourier transform
!     --------

!**   Interface.
!     ----------
!        *CALL* *SC2WRFTC(...)*

!        Explicit arguments :
!        --------------------
!          INPUT:
!            LDIO      - .TRUE. if IO scheme.
!            KGL1      - first latitude.
!            KGL2      - last latitude.
!            KFIELDS   - number of fields in PGA.
!            KSTRIDE   - Buffer stride.
!            KLENGPB   - dimension of PGPB.
!            KLENB     - dimension of ZDFBUF.
!            KIOFOU    - MIO ref for fourier file.
!            KSTAB     - start addresses in Fourier buffer.
!            PGA       - grid point array.

!          OUTPUT:
!            PGPB      - fourier buffer.

!        Implicit arguments :
!        --------------------
!          INPUT:
!          * yomdim:
!            NDGSA     - lower bound for latitudes, including polar
!                        and extra-polar latitudes.
!            NDGEN     - upper bound for latitudes, including polar
!                        and extra-polar latitudes.
!            NTCMAX    - (small) truncation for transmission coefficients.
!            NPROMA    - first dimension of PGA.
!          * yomsc2:
!            NSTABUF   - Array dimensioned to (NDGSA:NDGEN).
!                        Start address for each row in grid-point buffers.
!          * yomgem:
!            NMENTC    - Array dimensioned to (NDGSA:NDGEN).
!                        For a latitude row JGL, NMENTC(JGL) is the zonal
!                        truncation corresponding to global truncation NTCMAX.

!     Method.
!     -------

!     Externals.
!     ----------
!       Calls MIOWRITE - write out buffer (MIO routine)
!       Called by SCAN2MSM/DM


!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        K. YESSAD (METEO-FRANCE/CNRM/GMAP)

!     Modifications.
!     --------------
!        Original : 96-09-03
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)


!     INPUT:
      LOGICAL,INTENT(IN)  :: LDIO
      INTEGER,INTENT(IN)  :: KGL1,KGL2,KFIELDS,KSTRIDE
      INTEGER,INTENT(IN)  :: KLENGPB,KLENB,KIOFOU
      INTEGER,INTENT(IN)  :: KSTAB(NDGSA:NDGEN)
      REAL   ,INTENT(IN) :: PGA(NPROMA,KFIELDS)
!     OUTPUT:
      REAL   ,INTENT(OUT)  :: PGPB(KLENGPB)
!     Interface not yet coded.
!     LOCAL:
      REAL ZDFBUF(KLENB)

!     ------------------------------------------------------------------

      DO JGL=KGL1,KGL2

!*       1.    COPY VARIABLES.

        IF(LDIO) THEN
          DO JM=0,NMENTC(JGL)
            IR=2*JM+1+NSTABUF(JGL)
            II=IR+1
!DIR$       IVDEP
            DO JF=1,KFIELDS
              ZDFBUF(JM*KSTRIDE+2*JF-1)=PGA(IR,JF)
              ZDFBUF(JM*KSTRIDE+2*JF  )=PGA(II,JF)
            ENDDO
          ENDDO
        ELSE
          DO JM=0,NMENTC(JGL)
            IR=2*JM+1+NSTABUF(JGL)
            II=IR+1
!DIR$       IVDEP
            DO JF=1,KFIELDS
              PGPB(KSTAB(JGL)+JM*KSTRIDE+2*JF-1) =PGA(IR,JF)
              PGPB(KSTAB(JGL)+JM*KSTRIDE+2*JF  ) =PGA(II,JF)
            ENDDO
          ENDDO
        ENDIF

!*       2.    WRITE OUT FOURIER DATA.

        IF(LDIO) THEN
          IZDFBUF=LOC(ZDFBUF)
          ILEN=(NMENTC(JGL)+1)*KSTRIDE
          IREC=JGL
          CALL MIOWRITE(KIOFOU,IREC,ILEN,IZDFBUF,'WAIT')
        ENDIF

      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SC2WRFTC
