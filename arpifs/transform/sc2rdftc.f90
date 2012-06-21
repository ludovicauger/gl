      SUBROUTINE SC2RDFTC(LDIO,KGL1,KGL2,KFIELDS,KSTRIDE,KLENGPB,KLENB
     &                   ,KIOFOU,KSTAB,PGPB,PGA)

      USE YOMDIM   , ONLY : NDGSA    ,NDGEN    ,NPROMA
      USE YOMGEM   , ONLY : NMENTC
      USE YOMSC2   , ONLY : NSTABUF

#ifdef DOC

!**** *SC2RDFTC* - Read transmission coefficients necessary for simplified 
!                  physics in Fourier data before inverse Fourier transform.


!     Purpose.  Read in Fourier data before inverse Fourier transform
!     --------

!**   Interface.
!     ----------
!       *CALL* *SC2RDFTC(...)*

!        Explicit arguments :
!        --------------------
!          INPUT:
!            LDIO      - .TRUE. if IO scheme.
!            KGL1      - first latitude.
!            KGL2      - last latitude.
!            KFIELDS   - number of fields in PGA.
!            KSTRIDE   - Buffer stride.
!            KLENGPB   - dimension of PGPB.
!            KLENB     - dimension of ZIFBUF.
!            KIOFOU    - MIO ref for fourier file.
!            KSTAB     - start addresses in Fourier buffer.
!            PGPB      - fourier buffer.

!          OUTPUT:
!            PGA       - grid point array.

!        Implicit arguments :  None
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

!     Externals.   SC2RDFTCB - basic copying routine
!     ----------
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
      REAL   ,INTENT(IN)  :: PGPB(KLENGPB)  
!     OUTPUT:
      REAL   ,INTENT(OUT) :: PGA(NPROMA,KFIELDS)
!     Interface not yet coded.
!     LOCAL:
      REAL ZIFBUF(KLENB)

!     ------------------------------------------------------------------

      DO JGL=KGL1,KGL2

!*       1.    READ IN FOURIER DATA.

        INMENTC=NMENTC(JGL)
        ILEN=KSTRIDE*INMENTC+2*KFIELDS
        IBLKS=(ILEN-1)/512+1
        ILEN=IBLKS*512
        IREC=JGL
        IF(LDIO) THEN
          IZBUF=LOC(ZIFBUF)
          CALL MIOREAD(KIOFOU,IREC,ILEN,IZBUF,'WAIT')
        ENDIF

!*       2.    COPY VARIABLES.

        ISTADR=NSTABUF(JGL)
        ISTGB=KSTAB(JGL)
        ILAT=JGL
        CALL SC2RDFTCB(LDIO,KFIELDS,ISTADR,ISTGB,KSTRIDE,KLENGPB
     &              ,KLENB,NPROMA,INMENTC,PGPB,ZIFBUF,PGA)

      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SC2RDFTC
