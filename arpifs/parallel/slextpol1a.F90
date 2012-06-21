#ifdef RS6K
@PROCESS STRICT
#endif
SUBROUTINE SLEXTPOL1A(KSLWIDE,KSLSTA,KSLONL,KSLOFF,KASLB1,&
 & KDGLG,KDGSAG,KDGENG,KDGSAL,KDGENL,KLOENG,&
 & KFRSTLOFF,KYFRSTACTLAT,KYLSTACTLAT,&
 & KFIXFLD,KMASK1,KMASK2,KMASK2A,KMASK3,&
 & KFLDSLB,PB1A,PARSLB)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT

#ifdef DOC

!****-------------------------------------------------------------------
!**** *SLEXTPOL1A* - Communication for horizontal interpolations: 
!                   Special Pole treatment.
!                   Particular version used in SL scheme when "on demand"
!                   communications are activated.

!                  This routine is called only if distributed memory.
!                  Computations are DM-local.
!                  This routine assumes that there are exactly three 
!                  extra-longitudes: jlon=0, jlon=ndlon+1, jlon=ndlon+2.
!                  Special version for SLCOMM2A
!****-------------------------------------------------------------------
!     Purpose.
!     --------
!**   Interface.
!     ----------
!        *CALL* *SLEXTPOL1A(...)*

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
!        - PARSLB     : parity for extra-polar calculations.
!        - KDGLG      : number of latitude rows
!        - KDGSAG     : Global version of KDGSA
!        - KDGENG     : Global version of KDGEN
!        - KDGSAL     : Local version of KDGSA , always 1
!        - KDGENL     : No. of latitude rows for which this process has grid
!                       points
!        - KLOENG     : Number of grid points per latitude
!        - KFRSTLOFF  : offset for first lat of own a-set in grid-point space,
!                        i.e. kfrstloff=kfrstlat(myseta)-1
!        - KYFRSTACTLAT: first actual lat on this PE in grid-point space,
!                        it is kfrstlat(myseta)
!        - KYLSTACTLAT : last actual lat on this PE in grid-point space,
!                        it is klstlat(myseta)
!        - KFIXFLD    : description of 'fixed' fields (to be processed)
!        - KMASK1       : Mask1 for on demand-comms (not used)
!        - KMASK2/A     : Mask2 for on demand-comms (not used)

!        INPUT/OUTPUT:
!        - KMASK3       : Mask2 for on demand-comms (initialised & updated)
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
!       02-10-01  G.Mozdzynski     support for radiation on-demand comms
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLWIDE 
INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGSAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGENG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGSAL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGENL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDSLB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLSTA(KDGSAL-KSLWIDE:KDGENL+KSLWIDE) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLONL(KDGSAL-KSLWIDE:KDGENL+KSLWIDE) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLOFF(KDGSAL-KSLWIDE:KDGENL+KSLWIDE) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGLG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLOENG(KDGSAG:KDGENG) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFRSTLOFF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KYFRSTACTLAT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KYLSTACTLAT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIXFLD(2) 
INTEGER(KIND=JPIM)               :: KMASK1(KASLB1+4) ! Argument NOT used
INTEGER(KIND=JPIM)               :: KMASK2(KASLB1+4) ! Argument NOT used
INTEGER(KIND=JPIM)               :: KMASK2A(KASLB1+4) ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(OUT)   :: KMASK3(KASLB1+4) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1A(KASLB1,KFLDSLB,1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PARSLB(KFLDSLB) 
!     INPUT/OUTPUT:
INTEGER(KIND=JPIM) :: IEND, IGLGLO, IGLLOC, IGLSGLO, IGLSLOC, ILFB,&
 & ILPT, ILSB, IPT, IPTF, IST, JFLD, JGLLOC, &
 & JLP  

LOGICAL :: LLNOR, LLSUD
INTEGER(KIND=JPIM) :: JPT
INTEGER(KIND=JPIM) :: IPTA(KASLB1),JPTA(KASLB1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ** Search through all latitudes within halo region.

IF (LHOOK) CALL DR_HOOK('SLEXTPOL1A',0,ZHOOK_HANDLE)
ILSB=MAX(KDGSAG,KYFRSTACTLAT-KSLWIDE)-KFRSTLOFF
ILFB=MIN(KDGENG,KYLSTACTLAT +KSLWIDE)-KFRSTLOFF

!     ** Fix extra data required that has not been communicated:
!        1) pole mimics from core data.
!        2) end of latitude star copies (extmerb equivalent operations).

CALL GSTATS(1130,0)
!$OMP  PARALLEL&
!$OMP& PRIVATE(JGLLOC,IGLGLO,LLNOR,LLSUD,IGLSGLO,IGLLOC,IGLSLOC,&
!$OMP&        JLP,ILPT,IPT,IPTF,JFLD,IST,IEND,JPT,IPTA,JPTA)

!$OMP DO

DO JGLLOC=ILSB,ILFB

  IGLGLO=JGLLOC+KFRSTLOFF
  LLNOR=(IGLGLO >= KDGSAG).AND.(IGLGLO <= 0)
  LLSUD=(IGLGLO >= KDGLG+1).AND.(IGLGLO <= KDGENG)

  IF (LLNOR.OR.LLSUD) THEN

    IF (LLNOR) IGLSGLO=1-IGLGLO
    IF (LLSUD) IGLSGLO=2*KDGLG+1-IGLGLO

!         * Local view also required.

    IGLLOC=IGLGLO-KFRSTLOFF
    IGLSLOC=IGLSGLO-KFRSTLOFF

!         * Determine which mimic points come from this processors core region.

    DO JLP=KSLSTA(IGLLOC),KSLONL(IGLLOC)+KSLSTA(IGLLOC)-1

      ILPT=MOD(JLP-1+KLOENG(IGLGLO),KLOENG(IGLGLO))+1
      IPT =KSLOFF(IGLLOC)+&
       & MOD(ILPT-KSLSTA(IGLLOC)+KLOENG(IGLGLO),KLOENG(IGLGLO))  
      IPTF=KSLOFF(IGLSLOC)+&
       & MOD(ILPT-KSLSTA(IGLSLOC)+KLOENG(IGLSGLO),KLOENG(IGLSGLO))  
      IF(IPT >= KASLB1 .OR. IPT < 1 .OR. IPTF >= KASLB1 .OR. IPTF < 1 ) THEN
        WRITE(NULOUT,'(A,14I8)') ' ***** SLEXTPOL1A ERROR ***** ',&
         & IPT,IPTF,ILPT,JLP,IGLLOC,IGLGLO,IGLSLOC,&
         & KASLB1,KSLOFF(IGLLOC),KSLOFF(IGLSLOC),&
         & KSLSTA(IGLLOC),KSLSTA(IGLSLOC),&
         & KLOENG(IGLGLO),KLOENG(IGLSGLO)  
        CALL ABOR1(' SLEXTPOL1A ERROR ')
      ENDIF
     
!           update only if the polar mimic points are required on this processor

      JPT=IPT
      IF ( (KSLOFF(IGLSLOC) <= IPTF).AND.&
       & (IPTF <= KSLOFF(IGLSLOC)+KSLONL(IGLSLOC)-1) ) JPT=IPTF  
      IPTA(JLP-KSLSTA(IGLLOC)+1)=IPT
      JPTA(JLP-KSLSTA(IGLLOC)+1)=JPT
    ENDDO

!           The mirrored latitudes close to the poles require correction for 
!           symmetric and antisymmetric properties (PARSLB).

    DO JFLD=KFIXFLD(1),KFIXFLD(2)
      DO JLP=1,KSLONL(IGLLOC)
        PB1A(IPTA(JLP)+1,JFLD,1)=PARSLB(JFLD)*PB1A(JPTA(JLP)+1,JFLD,1)
      ENDDO
    ENDDO

    DO JLP=1,KSLONL(IGLLOC)
      KMASK3(JPTA(JLP)+1)=2
    ENDDO

  ENDIF

ENDDO
!$OMP END DO

!     ** If complete latitude present we correct for additional points
!        required at start/finish for interpolation star.

!$OMP DO
DO JGLLOC=ILSB,ILFB
  IF (KLOENG(JGLLOC+KFRSTLOFF) == KSLONL(JGLLOC)) THEN
    IST =KSLOFF(JGLLOC)-1
    IEND=KSLOFF(JGLLOC)+KLOENG(JGLLOC+KFRSTLOFF)
    DO JFLD=KFIXFLD(1),KFIXFLD(2)
      PB1A(IST +1,JFLD,1)=PB1A(IEND ,JFLD,1)
      PB1A(IEND+1,JFLD,1)=PB1A(IST+2,JFLD,1)
      PB1A(IEND+2,JFLD,1)=PB1A(IST+3,JFLD,1)
    ENDDO
    KMASK3(IEND)=2
    KMASK3(IST+2)=2
    KMASK3(IST+3)=2
  ENDIF
ENDDO
!$OMP END DO

!$OMP END PARALLEL
CALL GSTATS(1130,1)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SLEXTPOL1A',1,ZHOOK_HANDLE)
END SUBROUTINE SLEXTPOL1A
