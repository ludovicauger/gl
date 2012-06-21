SUBROUTINE SLEXTPOL1(KSLWIDE,KSLSTA,KSLONL,KSLOFF,KASLB1, KFLDSLB, &
     &              PB1A,PARSLB)


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT
USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG   ,NDGSAL   ,NDGENL
USE YOMGEM   , ONLY : NLOENG
USE YOMLUN   , ONLY : NULOUT
USE YOMMASK  , ONLY : MASK_SL1, MASK_SL2, &
       &              NFIXSFLD, LSLONDEM_ACTIVE


#ifdef DOC

!****-------------------------------------------------------------------
!**** *SLEXTPOL1* - Communication for horizontal interpolations: 
!                   Special Pole treatment.
!                   Particular version used in SL scheme when "on demand"
!                   communications are activated.

!                  This routine is called only if distributed memory.
!                  Computations are DM-local.
!                  This routine assumes that there are exactly three 
!                  extra-longitudes: jlon=0, jlon=ndlon+1, jlon=ndlon+2.
!****-------------------------------------------------------------------
!     Purpose.
!     --------
!**   Interface.
!     ----------
!        *CALL* *SLEXTPOL1(...)*

!        Explicit arguments :
!        --------------------
!        INPUT:
!        - KSLWIDE    : number of rows the model lagged part runs behind.
!        - KSLSTA     : interpolation buffer start position of grid columns 
!                       on latitudes.
!        - KSLONL     : interpolation buffer number of grid column on latitudes.
!        - KSLOFF     : interpolation buffer offset to start of each row in
!                       the interpolation buffer.
!        - KASLB1     : local inner dimension of interpolation buffer.
!        - KFLDSLB    : number of fields.
!          KFIXFLD        - description of 'fixed' fields.
!        - PARSLB     : parity for extra-polar calculations.

!        INPUT/OUTPUT:
!        - PB1A       : fields to be computed at the extra-polar latitudes.

!        Implicit arguments :
!        --------------------

!     Externals.
!     ----------
!      None.
!      Is called by SCAN2MDM, SCAN2MTL, CPCLIMI, CPCLIMO, FPMODPREC.

!     Method.
!     -------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about distributed memory.

!     Author.
!     -------
!       Lars ISAKSEN (ECMWF), OCTOBER 1995.

!     Modifications.
!     --------------
!       K. YESSAD (JAN 1998): 
!        - extension to any value of NDGSUR.
!        - merge with FPEXTPOL: can now be used also for FULL-POS buffers. 
!        - some cleaning.
!       Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!       99-06-21  Remove !OCL SCALAR   D.SALMOND
!       99-09-21  Mods for 'On demand' Semi-Lagrangian Communications D.SALMOND

!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     INPUT:
INTEGER_M,INTENT(IN) :: KSLWIDE
INTEGER_M,INTENT(IN) :: KSLSTA(NDGSAL-KSLWIDE:NDGENL+KSLWIDE)
INTEGER_M,INTENT(IN) :: KSLONL(NDGSAL-KSLWIDE:NDGENL+KSLWIDE)
INTEGER_M,INTENT(IN) :: KSLOFF(NDGSAL-KSLWIDE:NDGENL+KSLWIDE)
INTEGER_M,INTENT(IN) :: KASLB1
INTEGER_M,INTENT(IN) :: KFLDSLB

REAL_B,INTENT(IN) :: PARSLB(KFLDSLB)
!     INPUT/OUTPUT:
REAL_B,INTENT(INOUT) :: PB1A(KASLB1,KFLDSLB,1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, IGLGLO, IGLLOC, IGLSGLO, IGLSLOC, ILFB,&
             &ILPT, ILSB, IPT, IPTF, IST, JFLD, JGLLOC, &
             &JLP
INTEGER_M :: KFIXFLD(2)

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLNOR, LLSUD



IF(LSLONDEM_ACTIVE)THEN
  KFIXFLD(1)=NFIXSFLD(1)
  KFIXFLD(2)=NFIXSFLD(2)
ELSE
  KFIXFLD(1)=1
  KFIXFLD(2)=KFLDSLB
ENDIF

!     ** Search through all latitudes within halo region.

ILSB=MAX(NDGSAG,MYFRSTACTLAT-KSLWIDE)-NFRSTLOFF
ILFB=MIN(NDGENG,MYLSTACTLAT +KSLWIDE)-NFRSTLOFF

!     ** Fix extra data required that has not been communicated:
!        1) pole mimics from core data.
!        2) end of latitude star copies (extmerb equivalent operations).

!$OMP  PARALLEL&
!$OMP& PRIVATE(JGLLOC,IGLGLO,LLNOR,LLSUD,IGLSGLO,IGLLOC,IGLSLOC,&
!$OMP&        JLP,ILPT,IPT,IPTF,JFLD,IST,IEND)

!$OMP DO SCHEDULE(STATIC,1)

DO JGLLOC=ILSB,ILFB

  IGLGLO=JGLLOC+NFRSTLOFF
  LLNOR=(IGLGLO >= NDGSAG).AND.(IGLGLO <= 0)
  LLSUD=(IGLGLO >= NDGLG+1).AND.(IGLGLO <= NDGENG)

  IF (LLNOR.OR.LLSUD) THEN

    IF (LLNOR) IGLSGLO=1-IGLGLO
    IF (LLSUD) IGLSGLO=2*NDGLG+1-IGLGLO

!         * Local view also required.

    IGLLOC=IGLGLO-NFRSTLOFF
    IGLSLOC=IGLSGLO-NFRSTLOFF

!         * Determine which mimic points come from this processors core region.

    DO JLP=KSLSTA(IGLLOC),KSLONL(IGLLOC)+KSLSTA(IGLLOC)-1

      ILPT=MOD(JLP-1+NLOENG(IGLGLO),NLOENG(IGLGLO))+1
      IPT =KSLOFF(IGLLOC)+&
       &MOD(ILPT-KSLSTA(IGLLOC)+NLOENG(IGLGLO),NLOENG(IGLGLO))
      IPTF=KSLOFF(IGLSLOC)+&
       &MOD(ILPT-KSLSTA(IGLSLOC)+NLOENG(IGLSGLO),NLOENG(IGLSGLO))
      IF(IPT >= KASLB1 .OR. IPT < 1 .OR. IPTF >= KASLB1 .OR. IPTF < 1 ) THEN
        WRITE(NULOUT,'(A,14I8)') ' ***** SLEXTPOL1 ERROR ***** ',&
              &IPT,IPTF,ILPT,JLP,IGLLOC,IGLGLO,IGLSLOC,&
              &KASLB1,KSLOFF(IGLLOC),KSLOFF(IGLSLOC),&
              &KSLSTA(IGLLOC),KSLSTA(IGLSLOC),&
              &NLOENG(IGLGLO),NLOENG(IGLSGLO)
        CALL ABOR1(' SLEXTPOL1 ERROR ')
      ENDIF
     

!           update only if the polar mimic points are required on this processor

      IF ( (KSLOFF(IGLSLOC) <= IPTF).AND.&
       &(IPTF <= KSLOFF(IGLSLOC)+KSLONL(IGLSLOC)-1) ) THEN
        DO JFLD=KFIXFLD(1),KFIXFLD(2)
          PB1A(IPT+1,JFLD,1)=PB1A(IPTF+1,JFLD,1)
        ENDDO
        IF(NPROC.GT.1.AND.LSLONDEM_ACTIVE)MASK_SL2(IPTF+1)=1
      ENDIF

!           The mirrored latitudes close to the poles require correction for 
!           symmetric and antisymmetric properties (PARSLB).

      DO JFLD=KFIXFLD(1),KFIXFLD(2)
        PB1A(IPT+1,JFLD,1)=PARSLB(JFLD)*PB1A(IPT+1,JFLD,1)
      ENDDO
      IF(NPROC.GT.1.AND.LSLONDEM_ACTIVE)MASK_SL2(IPT+1)=1

    ENDDO

  ENDIF

ENDDO
!$OMP END DO

!     ** If complete latitude present we correct for additional points
!        required at start/finish for interpolation star.

!$OMP DO
DO JGLLOC=ILSB,ILFB
  IF (NLOENG(JGLLOC+NFRSTLOFF) == KSLONL(JGLLOC)) THEN
    IST =KSLOFF(JGLLOC)-1
    IEND=KSLOFF(JGLLOC)+NLOENG(JGLLOC+NFRSTLOFF)
    DO JFLD=KFIXFLD(1),KFIXFLD(2)
      PB1A(IST +1,JFLD,1)=PB1A(IEND ,JFLD,1)
      PB1A(IEND+1,JFLD,1)=PB1A(IST+2,JFLD,1)
      PB1A(IEND+2,JFLD,1)=PB1A(IST+3,JFLD,1)
    ENDDO
    IF(NPROC.GT.1.AND.LSLONDEM_ACTIVE)THEN
      MASK_SL2(IEND)=1
      MASK_SL2(IST+2)=1
      MASK_SL2(IST+3)=1
    ENDIF
  ENDIF
ENDDO
!$OMP END DO

!$OMP END PARALLEL

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SLEXTPOL1
