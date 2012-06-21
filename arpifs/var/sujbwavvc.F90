SUBROUTINE SUJBWAVVC (KPROMA,KMAXFLDS,KNGPBLKS,PGPP,&
                      &KVORT0,KDIVT0,KTT0,KQT0,KO3T0,KSVT0,KSPT0)

!      SUJBWAVVC - Calculate vertical correlations for wavelet Jb

!     Arguments :
!     -----------
!     Input:
!       KPROMA,KMAXFLDS,KNGPBLKS - dimensioning for PGPP
!       PLON   - longitudes of gridpoints
!       PLAT   - latitudes of gridpoints
!       KVORT0 - index to zonal wind at time t
!       KDIVT0 - index to meridional wind at time t
!       KTT0   - index to temperature at time t
!       KQT0   - index to specific humidity at time t
!       KO3T0  - index to ozone at time t
!       KSVT0  - index to passive tracer at time t
!       KSPT0  - index to surface pressure variable at time t

!     Implicit Output: VCORVO, etc. vertical correlation structures

!     Author:  M. Fisher  *ECMWF* (based on JBVCORG)
!     -------

!     Modifications:
!     --------------
!     ORIGINAL   1998-06-23.
!     M. Fisher :2000-08-24 - Distributed the matrices
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,LSPO3
USE YOMJG    , ONLY : LNOQ
USE YOMWAVELET,ONLY : MSCALE   ,WAVELET_VCOR_STRUCT,&
                      &VCORVO, VCORTPS, VCORD, VCORQ, VCORO3
USE MPL_MODULE


IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KPROMA,KMAXFLDS,KNGPBLKS, &
                       & KVORT0,KDIVT0,KTT0,KQT0,KO3T0,KSVT0,KSPT0
REAL_B, DIMENSION(KPROMA,KMAXFLDS,KNGPBLKS), INTENT(IN) :: PGPP

REAL_B :: ZTPS0(KPROMA,NFLEVG+1,KNGPBLKS)

!     ------------------------------------------------------------------

!                   Vorticity

CALL UPDM (PGPP,KVORT0,NFLEVG,VCORVO(MSCALE))

!                 Divergence

CALL UPDM (PGPP,KDIVT0,NFLEVG,VCORD(MSCALE))

!                 Unbalanced Mass

ZTPS0(:,1:NFLEVG,:) = PGPP(:,KTT0:KTT0+NFLEVG-1,:)
ZTPS0(:,NFLEVG+1,:) = PGPP(:,KSPT0,:)

CALL UPDM (ZTPS0,1,NFLEVG+1,VCORTPS(MSCALE))

!                 Specific humidity

IF (.NOT.LNOQ) THEN
  CALL UPDM (PGPP,KQT0,NFLEVG,VCORQ(MSCALE))
ENDIF

!                 Ozone

IF (LSPO3) THEN
  CALL UPDM (PGPP,KO3T0,NFLEVG,VCORO3(MSCALE))
ENDIF

!                 Passive Tracer

RETURN

CONTAINS
SUBROUTINE UPDM (PGPBUF,KPLEV1,KNLEVG,PVC)

USE YOMCST   , ONLY : RPI
USE YOMMP    , ONLY : MYPROC, NPRCIDS, MYSETA, MYSETB, NPTRFRSTLAT
USE YOMCT0   , ONLY : NPROC,  NPRGPNS
USE YOMGEM   , ONLY : NSTAGP, NLOENG, NGPTOT, NGPTOTG, NBDYSZ
USE YOMDIM   , ONLY : NDGLG
USE YOMGC    , ONLY : GELAM, GELAT
USE YOMTAG   , ONLY : MTAGDISTGP
USE YOMMPI   , ONLY : MREALT

REAL_B, DIMENSION(:,:,:), INTENT(IN) :: PGPBUF
INTEGER_M, INTENT(IN) :: KPLEV1, KNLEVG

TYPE(WAVELET_VCOR_STRUCT), INTENT(INOUT) :: PVC

INTEGER_M, PARAMETER :: JP_BATCH_SIZE=20000

INTEGER_M :: JLATGP, JLONGP, ILAT, ILON, JLON, JLAT, JI, JJ, ILM, &
           & ITAG, IGP, ILATN, I_BATCH_SIZE, &
           & JRECEIVER, IRECEIVER, JSENDER, ISENDER, JCOL, ICHUNK, I
INTEGER_M :: IGM(JP_BATCH_SIZE), IPE(JP_BATCH_SIZE), IL(JP_BATCH_SIZE)
REAL_B    :: ZLONGP, ZLATGP, ZDLON
REAL_B    :: ZCOLUMN(KNLEVG,JP_BATCH_SIZE), ZGELAMG(NGPTOTG), ZGELATG(NGPTOTG)

INTERFACE
#include "gatherbdy.h"
END INTERFACE

!     Gather the longitudes and latitudes of all gridpoints

CALL GATHERBDY (GELAM,ZGELAMG)
CALL GATHERBDY (GELAT,ZGELATG)

!     Loop over all gridpoints

ITAG=MTAGDISTGP
IGP=0
I_BATCH_SIZE=0

DO JLATGP=1,NDGLG
  DO JLONGP=1,NLOENG(JLATGP)
    IGP =IGP +1
    I_BATCH_SIZE = I_BATCH_SIZE+1
    ZLONGP=ZGELAMG(IGP)
    ZLATGP=ZGELATG(IGP)

!     Translate global indices to local indices and processor number

    CALL GL2LL (JLATGP,JLONGP,IPE(I_BATCH_SIZE),ILAT,ILON)

    IL(I_BATCH_SIZE)=ILON+NSTAGP(ILAT)-1

!     Find out which processor needs the column, and which matrix is
!     updated by the column.

    ILATN=1
    DO JLAT=1,PVC%NLATSG-1
      IF (ZLATGP>0.5_JPRB*(PVC%LATSG(JLAT)+PVC%LATSG(JLAT+1))) EXIT
      ILATN=ILATN+1
    ENDDO

    I=SUM(PVC%NLONSG(1:ILATN-1))+1
    ZDLON  = 2.0_JPRB * RPI / PVC%NLONSG(ILATN)
    DO JLON=1,PVC%NLONSG(ILATN)-1
      IF (ABS(PVC%LON0G(ILATN)+REAL(JLON-1,JPRB)*ZDLON - ZLONGP) &
        &   <=0.5_JPRB*ZDLON  .OR.  &
        & ABS(PVC%LON0G(ILATN)+REAL(JLON-1,JPRB)*ZDLON - ZLONGP) &
        &   >=2.0_JPRB*RPI-0.5*ZDLON ) EXIT
      I=I+1
    ENDDO
    IGM(I_BATCH_SIZE)=I

!     Cycle the loop until we have processed JP_BATCH_SIZE gridpoints

    IF (I_BATCH_SIZE<JP_BATCH_SIZE .AND. IGP/=NGPTOTG) CYCLE

!     Send all the columns which I own and which IRECEIVE wants

    ITAG=ITAG+1
    IRECEIVER=MYPROC

    DO JRECEIVER=1,NPROC-1
      IRECEIVER=1+MOD(IRECEIVER,NPROC)

      ICHUNK=0
      DO JCOL=1,I_BATCH_SIZE
        IF (MYPROC == IPE(JCOL) .AND. PVC%NPELIST(IGM(JCOL))==IRECEIVER) THEN
          ICHUNK=ICHUNK+1
          ZCOLUMN(:,ICHUNK) = &
    &      PGPBUF(1+MOD(IL(JCOL)-1,KPROMA),KPLEV1:KPLEV1+KNLEVG-1, &
    &             1+(IL(JCOL)-1)/KPROMA)
        ENDIF
      ENDDO

      IF (ICHUNK>0) THEN
        CALL MPL_SEND (ZCOLUMN(:,1:ICHUNK), KDEST=NPRCIDS(IRECEIVER), &
               &       KTAG=ITAG, CDSTRING='SUJBWAVVC:')
      ENDIF
    ENDDO

!     Loop over processors which are sending me stuff, starting with myself

    ISENDER=MYPROC-1

    SENDER_LOOP: DO JSENDER=1,NPROC
      ISENDER=1+MOD(ISENDER,NPROC)

      ICHUNK=0
      DO JCOL=1,I_BATCH_SIZE
        IF (ISENDER == IPE(JCOL) .AND. PVC%NPELIST(IGM(JCOL))==MYPROC) THEN
          ICHUNK=ICHUNK+1
          IF (ISENDER==MYPROC) THEN
            ZCOLUMN(:,ICHUNK) = &
    &        PGPBUF(1+MOD(IL(JCOL)-1,KPROMA),KPLEV1:KPLEV1+KNLEVG-1, &
    &               1+(IL(JCOL)-1)/KPROMA)
          ENDIF
        ENDIF
      ENDDO

      IF (ICHUNK>0 .AND. ISENDER/=MYPROC) THEN
        CALL MPL_RECV (ZCOLUMN(:,1:ICHUNK), KSOURCE=NPRCIDS(ISENDER), &
               &       KTAG=ITAG, CDSTRING='SUJBWAVVC:')
      ENDIF

!     Update the covariances and means using running-mean formulae
!     (with Bessel's correction in the casse of the covariances).

      ICHUNK=0
      DO JCOL=1,I_BATCH_SIZE
        IF (ISENDER == IPE(JCOL) .AND. PVC%NPELIST(IGM(JCOL))==MYPROC) THEN
          ICHUNK=ICHUNK+1

          ILM=PVC%INDEXG2L(IGM(JCOL))
          PVC%NSAMPS(ILM)=PVC%NSAMPS(ILM)+1

          IF (PVC%NSAMPS(ILM)>1) THEN
!OCL NOVREC
            DO JJ=1,KNLEVG
              DO JI=1,KNLEVG
                PVC%MATS(JI,JJ,ILM) =                            &
                   &  ( REAL(PVC%NSAMPS(ILM)-2,JPRB)             &
                   &   /REAL(PVC%NSAMPS(ILM)-1,JPRB))            &
                   & *PVC%MATS(JI,JJ,ILM)                        &
                   & + (ZCOLUMN(JI,ICHUNK)-PVC%SAMPAV(JI,ILM))   &
                   &  *(ZCOLUMN(JJ,ICHUNK)-PVC%SAMPAV(JJ,ILM))   &
                   &  /REAL(PVC%NSAMPS(ILM),JPRB)
              ENDDO
            ENDDO
          ENDIF

          PVC%SAMPAV(:,ILM) = PVC%SAMPAV(:,ILM)            &
                 & + (ZCOLUMN(:,ICHUNK)-PVC%SAMPAV(:,ILM)) &
                 &  /REAL(PVC%NSAMPS(ILM),JPRB)
        ENDIF
      ENDDO

    ENDDO SENDER_LOOP

!    End of global loop over gridpoints

    I_BATCH_SIZE=0
  ENDDO
ENDDO

RETURN
END SUBROUTINE UPDM

END SUBROUTINE SUJBWAVVC
