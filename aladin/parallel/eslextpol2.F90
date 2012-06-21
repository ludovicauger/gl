#ifdef RS6K
@PROCESS STRICT
#endif
SUBROUTINE ESLEXTPOL2(KSLWIDE,KSLSTA,KSLONL,KSLOFF,KASLB1,&
  &KDGLG,KDGSAG,KDGENG,KDGSAL,KDGENL,KLOENG,&
  &KFRSTLOFF,KYFRSTACTLAT,KYLSTACTLAT,&
  &KFIXFLD,KMASK1,KMASK2,&
  &KFLDSLB,PB1A,PARSLB)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NDLUXG,NDGUXG
#ifdef DOC

!****-------------------------------------------------------------------
!**** *ESLEXTPOL2* - Communication for horizontal interpolations: 
!                   Special Bound. treatment 

!                  This routine is called only if distributed memory.
!                  Computations are DM-local.
!                  This routine assumes that there are exactly three 
!                  extra-longitudes: jlon=0, jlon=ndlon+1, jlon=ndlon+2.
!****-------------------------------------------------------------------
!     Purpose.
!     --------
!**   Interface.
!     ----------
!        *CALL* *ESLEXTPOL2(...)*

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
!        - KDGENL     : No. of latitude rows for which this process has grid points
!        - KLOENG     : Number of grid points per latitude
!        - KFRSTLOFF  : offset for first lat of own a-set in grid-point space,
!                        i.e. kfrstloff=kfrstlat(myseta)-1
!        - KYFRSTACTLAT: first actual lat on this PE in grid-point space,
!                        it is kfrstlat(myseta)
!        - KYLSTACTLAT : last actual lat on this PE in grid-point space,
!                        it is klstlat(myseta)
!        - KFIXFLD    : description of 'fixed' fields. (we process fields
!                       outside of this range)
!        - KMASK1     : Mask1 for on demand-comms (not used)
!        - KMASK2     : Mask2 for on demand-comms (not used)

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
!       Copy of SLEXTPOL for 'On demand' Semi-Lagrangian communications

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about distributed memory.

!     Author.
!     -------
!      Martin Janousek 

!     Modifications
!     -------------
!        Original : 01-03-16 (merge of ESLEXTPOL and SLEXTPOL2)
!        Modified : 03-05-19 - R. Ajjaji - correct OpenMP directives for IBM
!        M. Janousek+G. Radnoti: 03-09-11 : b-level fix: copy instead of using
!             halo values at east and west border
!        G. Radnoti: 23-09-23: phase up to ARPEGE/IFS slextpol:
!             I intentionally kept even the arguments necessary only
!             for ARPE./IFS  to keep the code close to its parent,
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     INPUT:
INTEGER_M,INTENT(IN) :: KSLWIDE
INTEGER_M,INTENT(IN) :: KSLSTA(KDGSAL-KSLWIDE:KDGENL+KSLWIDE)
INTEGER_M,INTENT(IN) :: KSLONL(KDGSAL-KSLWIDE:KDGENL+KSLWIDE)
INTEGER_M,INTENT(IN) :: KSLOFF(KDGSAL-KSLWIDE:KDGENL+KSLWIDE)
INTEGER_M,INTENT(IN) :: KASLB1
INTEGER_M,INTENT(IN) :: KFLDSLB
INTEGER_M,INTENT(IN) :: KDGLG
INTEGER_M,INTENT(IN) :: KDGSAG
INTEGER_M,INTENT(IN) :: KDGENG
INTEGER_M,INTENT(IN) :: KDGSAL
INTEGER_M,INTENT(IN) :: KDGENL
INTEGER_M,INTENT(IN) :: KFRSTLOFF
INTEGER_M,INTENT(IN) :: KYFRSTACTLAT
INTEGER_M,INTENT(IN) :: KYLSTACTLAT
INTEGER_M,INTENT(IN) :: KLOENG (KDGSAG:KDGENG)
INTEGER_M,INTENT(IN) :: KFIXFLD(2)
INTEGER_M            :: KMASK1(KASLB1+4)
INTEGER_M            :: KMASK2(KASLB1+4)

REAL_B,INTENT(IN) :: PARSLB(KFLDSLB)
!     INPUT/OUTPUT:
REAL_B,INTENT(INOUT) :: PB1A(KASLB1,KFLDSLB,1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, IGLGLO, IGLLOC, IGLSGLO, IGLSLOC, ILFB,&
             &ILPT, ILSB, IPT, IPTF, IST, JFLD, JGLLOC, &
             &JLP

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLNOR, LLSUD
INTEGER_M :: JPT
INTEGER_M :: IPTA(KASLB1),JPTA(KASLB1)


!     ** Search through all latitudes within halo region.

ILSB=MAX(KDGSAG,KYFRSTACTLAT-KSLWIDE)-KFRSTLOFF
ILFB=MIN(NDGUXG,KYLSTACTLAT +KSLWIDE)-KFRSTLOFF


!     ** If complete latitude present we correct for additional points
!        required at start/finish for interpolation star.
CALL GSTATS(1131,0)
!$OMP DO SCHEDULE(STATIC)
DO JGLLOC=ILSB,ILFB
  IF (KLOENG(JGLLOC+KFRSTLOFF) == KSLONL(JGLLOC)) THEN
    IST =KSLOFF(JGLLOC)-1
    IEND=KSLOFF(JGLLOC)+NDLUXG
    DO JFLD=1,KFIXFLD(1)-1
      PB1A(IST +1,JFLD,1)=PB1A(IST+2 ,JFLD,1)
      PB1A(IEND+1,JFLD,1)=PB1A(IEND,JFLD,1)
      PB1A(IEND+2,JFLD,1)=PB1A(IEND,JFLD,1)
    ENDDO
    DO JFLD=KFIXFLD(2)+1,KFLDSLB
      PB1A(IST +1,JFLD,1)=PB1A(IST+2 ,JFLD,1)
      PB1A(IEND+1,JFLD,1)=PB1A(IEND,JFLD,1)
      PB1A(IEND+2,JFLD,1)=PB1A(IEND,JFLD,1)
    ENDDO
! b-level modifs below /MJ+GR/
  ELSEIF (KSLSTA(JGLLOC) <= 1) THEN
    IST =KSLOFF(JGLLOC)-KSLSTA(JGLLOC)+1
    DO JFLD=1,KFIXFLD(1)-1
      PB1A(IST,JFLD,1)=PB1A(IST+1,JFLD,1)
    ENDDO
    DO JFLD=KFIXFLD(2)+1,KFLDSLB
      PB1A(IST,JFLD,1)=PB1A(IST+1,JFLD,1)
    ENDDO
  ELSEIF (KSLSTA(JGLLOC)+KSLONL(JGLLOC)-1 >= NDLUXG) THEN
    IEND=KSLOFF(JGLLOC)-KSLSTA(JGLLOC)+1+NDLUXG
    DO JFLD=1,KFIXFLD(1)-1
      PB1A(IEND+1,JFLD,1)=PB1A(IEND,JFLD,1)
      PB1A(IEND+2,JFLD,1)=PB1A(IEND,JFLD,1)
    ENDDO
    DO JFLD=KFIXFLD(2)+1,KFLDSLB
      PB1A(IEND+1,JFLD,1)=PB1A(IEND,JFLD,1)
      PB1A(IEND+2,JFLD,1)=PB1A(IEND,JFLD,1)
    ENDDO
  ENDIF
ENDDO
!$OMP END DO

!$OMP END PARALLEL
CALL GSTATS(1131,1)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ESLEXTPOL2
