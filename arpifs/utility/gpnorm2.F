      SUBROUTINE GPNORM2(KFIELDS,KSTAF,KGP,KIOGP,PGPBUF,KLENGPB,
     &                   KSTAGPB,LDIOGP,KPCKF,KEXPB)

!**** *GPNORM2*  - ROUTINE FOR CALCULATING GRID POINT NORM OF
!                  DATA STRUCTURES WRITTEN WITH SC2WRG

!     PURPOSE.
!     --------


!**   INTERFACE.
!     ----------

!        *CALL* *GPNORM2(...)*

!        INPUT:

!        KFIELDS   - number of fields to be extracted from wrk file
!        KSTAF     - first field to be extracted
!        KGP       - number of fields in wrk file
!        KIOGP     - MIO file reference number  (SM Only)
!        PGPBUF    - memory buffer ( used in case of no real IO)
!        KLENGPB   - lenght of memory buffer
!        KSTAGPB   - start adresses in memory buffer
!        LDIOGP    - .TRUE. for real IO
!        KPCKF     - packing factor
!        KEXPB     - number of bits used for exponent when packing


!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        L. Isaksen *ECMWF*

!     MODIFICATIONS.
!     --------------
!       Original : 96-07-07  Based on extgpf.F

!     -----------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NPROMA
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR
      USE YOMCT0   , ONLY : LMESSP
      USE YOMGEM   , ONLY : NLOEN    ,NGPTOT

      IMPLICIT LOGICAL (L)


      INTEGER,INTENT(IN)  :: KFIELDS,KGP,KIOGP
      LOGICAL,INTENT(IN)  :: LDIOGP
      INTEGER,INTENT(IN)  :: KLENGPB,KSTAF,KPCKF,KEXPB
      INTEGER,INTENT(IN)  :: KSTAGPB(NDGSA:NSLBR)
      REAL   ,INTENT(IN)  :: PGPBUF(:)
! === END OF INTERFACE BLOCK ===


      REAL ZFIELD(NGPTOT,KFIELDS)
      REAL ZGPP(NPROMA,KGP)

      INTERFACE
#include "sc2rdg.h"
      END INTERFACE


!     -----------------------------------------------------------------


!--- LOOP OVER LATITUDES

      IF (LMESSP) THEN

        IPCT=1
        MESSP_LOOP : DO JKGLO=1,NGPTOT,NPROMA
          IST=1
          IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
          CALL SC2RDG(NPROMA,IPCT,KGP,KIOGP,NDGSA,PGPBUF,
     &         KLENGPB,KSTAGPB(IPCT)+(JKGLO-1)*KGP,LDIOGP,
     &         IST,IEND,KPCKF,KEXPB,ZGPP)

!---      LOOP OVER NPROMA PACKAGE (Message Passing version)

          DO JF=1,KFIELDS
            DO JK=IST,IEND
              ZFIELD(JKGLO-1+JK,JF) = ZGPP(JK,JF+KSTAF-1)
            ENDDO
          ENDDO
        ENDDO  MESSP_LOOP

      ELSE

        IF(LDIOGP) THEN
          IMAXRECS=NDGEN-NDGSA+1
          IREADS=0
          IDUM=1
          CALL MIOBUFR(KIOGP,IDUM,ZDUM,ZDUM,IREADS)
          CALL MIOSREC(KIOGP,IREADS,0,IMAXRECS,0,0)
        ENDIF

        IROF=0
        SHMEM_LOOP : DO JJPCT=NDGSA,NSLBR
          IF (NSLBCT(3,JJPCT) .EQ. 1 ) THEN
            ISTROW  = MAX(1,NSLBCT(1,JJPCT))
            IENDROW = MIN(NDGL,NSLBCT(2,JJPCT))
            IPCT    = JJPCT
            IST     = NCIST(ISTROW)
            IEND    = NCIEND(IENDROW)
            CALL SC2RDG(NPROMA,IPCT,KGP,KIOGP,NDGSA,PGPBUF,
     &           KLENGPB,KSTAGPB(IPCT),LDIOGP,
     &           IST,IEND,KPCKF,KEXPB,ZGPP)
            DO JLAT=ISTROW,IENDROW

!--- LOOP OVER LONGITUDES  (Shared Memory version)

              DO JLON=1,NLOEN(JLAT)
                IROF = IROF+1
                IPTR = NSTABUF(JLAT)+JLON
                DO JF=1,KFIELDS
                  ZFIELD(IROF,JF) = ZGPP(IPTR,JF+KSTAF-1)
                ENDDO
              ENDDO
            ENDDO
          ENDIF
        ENDDO  SHMEM_LOOP
      ENDIF

!--- Now we have all the points in an NGPTOT data structure form
!    and we can calculate grid point norms

      ISTGLO=1
      ITYPE=1
      CALL GPNORM1(ZFIELD,NGPTOT,KFIELDS,ISTGLO,ITYPE)

!     -----------------------------------------------------------------

      RETURN
      END SUBROUTINE GPNORM2
