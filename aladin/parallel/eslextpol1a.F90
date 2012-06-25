#ifdef RS6K
@PROCESS STRICT
#endif
SUBROUTINE ESLEXTPOL1A(KSLWIDE,KSLSTA,KSLONL,KSLOFF,KASLB1,&
 & KDGLG,KDGSAG,KDGENG,KDGSAL,KDGENL,KLOENG,&
 & KFRSTLOFF,KYFRSTACTLAT,KYLSTACTLAT,&
 & KFIXFLD,KMASK1,KMASK2,KMASK2A,KMASK3,&
 & KFLDSLB,PB1A,PARSLB)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGUXG   ,NDLUXG
#ifdef DOC

!****-------------------------------------------------------------------
!**** *ESLEXTPOL1A* - Communication for horizontal interpolations: 
!                     Special Bound. treatment
!                   Particular version used in SL scheme when "on demand"
!                   communications are activated.
!                  Special version for SLCOMM2A
!                  This routine is called only if distributed memory.
!                  Computations are DM-local.
!                  This routine assumes that there are exactly three 
!                  extra-longitudes: jlon=0, jlon=ndlon+1, jlon=ndlon+2.
!****-------------------------------------------------------------------
!     Purpose.
!     --------
!**   Interface.
!     ----------
!        *CALL* *ESLEXTPOL1A(...)*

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
!        - KFIXFLD    : description of 'fixed' fields (to be processed)
!        - KMASK1     : Mask1 for on demand-comms (not used)
!        - KMASK2/A     : Mask2 for on demand-comms (not used)
!        INPUT/OUTPUT:
!        - KMASK3     : Mask2 for on demand-comms (initialised & updated)
!        - PB1A       : fields to be computed at the extra-polar latitudes.

!        Implicit arguments :
!        --------------------

!     Externals.
!     ----------
!      None.
!      Is called by SCAN2M, SCAN2MTL, CPCLIMI, CPCLIMO, FPMODPREC.

!     Method.
!     -------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about distributed memory.

!     Author.
!     -------
!      Martin Janousek 

!     Modifications.
!     --------------
!        Original : 01-03-16 (merge of ESLEXTPOL and SLEXTPOL1)
!        Modified : R. Ajjaji - 03-05-19 - correct OpenMP directives for IBM
!        M. Janousek+G. Radnoti: 03-09-11 : b-level fix: copy instead of using
!             halo values at east and west border
!        G. Radnoti: 23-09-23: phase up to ARPEGE/IFS slextpol:
!             I intentionally kept even the arguments necessary only
!             for ARPE./IFS  to keep the code close to its parent,
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        A.Bogatchev   08-Oct-2004 Phasing CY29
!        Y.Seity       29-09-2008  CY35 Bf for procs starting in E zone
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
INTEGER(KIND=JPIM)               :: KDGLG ! Argument NOT used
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
REAL(KIND=JPRB)                  :: PARSLB(KFLDSLB) ! Argument NOT used
!     INPUT/OUTPUT:
INTEGER(KIND=JPIM) :: IEND, ILFB, ILSB, IST, JFLD, JGLLOC

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('ESLEXTPOL1A',0,ZHOOK_HANDLE)
CALL GSTATS(1834,0)

!     ** Search through all latitudes within halo region.

ILSB=MAX(KDGSAG,KYFRSTACTLAT-KSLWIDE)-KFRSTLOFF
ILFB=MIN(NDGUXG,KYLSTACTLAT +KSLWIDE)-KFRSTLOFF

!     ** If complete latitude present we correct for additional points
!        required at start/finish for interpolation star.


DO JGLLOC=ILSB,ILFB
  IF (KLOENG(JGLLOC+KFRSTLOFF) == KSLONL(JGLLOC)) THEN
    IST =KSLOFF(JGLLOC)-1
    IEND=KSLOFF(JGLLOC)+NDLUXG
    DO JFLD=KFIXFLD(1),KFIXFLD(2)
      PB1A(IST +1,JFLD,1)=PB1A(IST+2 ,JFLD,1)
      PB1A(IEND+1,JFLD,1)=PB1A(IEND,JFLD,1)
      PB1A(IEND+2,JFLD,1)=PB1A(IEND,JFLD,1)
    ENDDO
    KMASK3(IEND)=2
    KMASK3(IST+2)=2
! b-level modifs below /MJ+GR/
  ELSEIF (KSLSTA(JGLLOC) <= 1) THEN
    IST = KSLOFF(JGLLOC)-KSLSTA(JGLLOC)+1
    DO JFLD=KFIXFLD(1),KFIXFLD(2)
      PB1A(IST,JFLD,1)=PB1A(IST+1,JFLD,1)
    ENDDO
    KMASK3(IST+1)=2
  ELSEIF (KSLSTA(JGLLOC)+KSLONL(JGLLOC)-1 >= NDLUXG .AND.&  
          & KSLSTA(JGLLOC)<=NDLUXG) THEN
    IEND=KSLOFF(JGLLOC)-KSLSTA(JGLLOC)+1+NDLUXG
    DO JFLD=KFIXFLD(1),KFIXFLD(2)
      PB1A(IEND+1,JFLD,1)=PB1A(IEND,JFLD,1)
      PB1A(IEND+2,JFLD,1)=PB1A(IEND,JFLD,1)
    ENDDO
    KMASK3(IEND )=2
  ENDIF
ENDDO

CALL GSTATS(1834,1)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESLEXTPOL1A',1,ZHOOK_HANDLE)
END SUBROUTINE ESLEXTPOL1A
