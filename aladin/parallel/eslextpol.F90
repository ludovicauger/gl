#ifdef RS6K
@PROCESS STRICT
#endif
SUBROUTINE ESLEXTPOL(YDSL,KDGSAG,KDGENG,KDGSAL,KDGENL,KFLDSLB,KLOENG,&
 & KFRSTLOFF,KYFRSTACTLAT,KYLSTACTLAT,KFIXFLD,KTYP,&
 & PB1A,KMASK2,KMASK3)

!****-------------------------------------------------------------------
!**** *ESLEXTPOL* - Communication for horizontal interpolations: 
!                     Special Bound. treatment

!                  This routine is called only if distributed memory.
!                  Computations are DM-local.
!                  This routine assumes that there are exactly three 
!                  extra-longitudes: jlon=0, jlon=ndlon+1, jlon=ndlon+2.
!****-------------------------------------------------------------------
!     Purpose.
!     --------
!**   Interface.
!     ----------
!        *CALL* *ESLEXTPOL(...)*

!        Explicit arguments :
!        --------------------
!        INPUT:
!        - YDSL       : SL_STRUCT definition
!        - KDGSAG     : global version of KDGSA
!        - KDGENG     : global version of KDGEN
!        - KDGSAL     : local version of KDGSA, always 1.
!        - KDGENL     : No. of latitude rows for which this proc has grid points
!        - KFLDSLB    : number of fields.
!        - KLOENG     : number of grid points per latitude
!        - KFRSTLOFF  : offset for first lat of own a-set in grid-point space,
!                        i.e. kfrstloff=kfrstlat(myseta)-1
!        - KYFRSTACTLAT: first actual lat on this PE in grid-point space,
!                        it is kfrstlat(myseta)
!        - KYLSTACTLAT : last actual lat on this PE in grid-point space,
!                        it is klstlat(myseta)
!        - KFIXFLD    : description of 'fixed' fields (to be processed)
!        - KTYP       : type of communication.
!                       KTYP=1: equivalent of the CY35 version of ESLEXTPOL
!                       KTYP=2: equivalent of the CY35 version of ESLEXTPOL2
!                       KTYP=3: equivalent of the CY35 version of ESLEXTPOL1
!                               if KMASK2 is provided.
!                               equivalent of the CY35 version of ESLEXTPOL1A
!                               if KMASK3 is provided.

!        INPUT/OUTPUT:
!        - PB1A       : fields to be computed at the extra-polar latitudes.

!        OPTIONAL OUTPUT:
!        At least one of these masks should be present if KTYP=3.
!        - KMASK2     : Mask2 for on demand-comms.
!        - KMASK3     : Mask3 for on demand-comms.

!        Implicit arguments :
!        --------------------

!     Externals.
!     ----------
!      None.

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
!        O.Spaniel     22-02-2006 Phasing CY31
!        K.Yessad      23-09-2008 Unified version
!        G. Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!        R. El Khatib  16-Feb-2012 Bugfix for B-level distribution : 
!                      extra SL-row on the left side starts at 0, not 1.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGUXG   ,NDLUXG
USE EINT_MOD , ONLY : SL_STRUCT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(SL_STRUCT),   INTENT(IN)    :: YDSL
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGSAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGENG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGSAL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGENL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDSLB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLOENG(KDGSAG:KDGENG) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFRSTLOFF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KYFRSTACTLAT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KYLSTACTLAT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIXFLD(2) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTYP
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1A(YDSL%NASLB1,KFLDSLB,1) 
INTEGER(KIND=JPIM),OPTIONAL,INTENT(OUT)   :: KMASK2(YDSL%NASLB1+4) 
INTEGER(KIND=JPIM),OPTIONAL,INTENT(OUT)   :: KMASK3(YDSL%NASLB1+4) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IEND, ILFB, ILSB, IST, JFLD, JGLLOC

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESLEXTPOL',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

IF (KTYP == 1) THEN

  ! KTYP=1: equivalent of the old ESLEXTPOL (no mask required).

  CALL GSTATS(1133,0)

  !     ** Search through all latitudes within halo region.

  ILSB=MAX(KDGSAG,KYFRSTACTLAT-YDSL%NSLWIDEN)-KFRSTLOFF
  ILFB=MIN(NDGUXG,KYLSTACTLAT +YDSL%NSLWIDES)-KFRSTLOFF

  !     ** If complete latitude present we correct for additional points
  !        required at start/finish for interpolation star.

!$OMP  PARALLEL&
!$OMP& PRIVATE(JGLLOC,JFLD,IST,IEND)

!$OMP DO SCHEDULE(STATIC)
  DO JGLLOC=ILSB,ILFB
    IF (KLOENG(JGLLOC+KFRSTLOFF) == YDSL%NSLONL(JGLLOC)) THEN
      IST =YDSL%NSLOFF(JGLLOC)-1
      IEND=YDSL%NSLOFF(JGLLOC)+NDLUXG
      DO JFLD=1,KFLDSLB
        PB1A(IST +1,JFLD,1)=PB1A(IST+2 ,JFLD,1)
        PB1A(IEND+1,JFLD,1)=PB1A(IEND,JFLD,1)
        PB1A(IEND+2,JFLD,1)=PB1A(IEND,JFLD,1)
      ENDDO
    ELSEIF (YDSL%NSLSTA(JGLLOC) <= 0) THEN
      ! b-level modifs below /MJ+GR/
      IST = YDSL%NSLOFF(JGLLOC)-YDSL%NSLSTA(JGLLOC)+1
      DO JFLD=1,KFLDSLB
        PB1A(IST,JFLD,1)=PB1A(IST+1,JFLD,1)
      ENDDO
    ELSEIF (YDSL%NSLSTA(JGLLOC)+YDSL%NSLONL(JGLLOC)-1 >= NDLUXG &
     & .AND. YDSL%NSLSTA(JGLLOC)<= NDLUXG) THEN
      IEND=YDSL%NSLOFF(JGLLOC)-YDSL%NSLSTA(JGLLOC)+1+NDLUXG
      DO JFLD=1,KFLDSLB
        PB1A(IEND+1,JFLD,1)=PB1A(IEND,JFLD,1)
        PB1A(IEND+2,JFLD,1)=PB1A(IEND,JFLD,1)
      ENDDO
    ENDIF
  ENDDO
!$OMP END DO

!$OMP END PARALLEL

  CALL GSTATS(1133,1)

ELSEIF (KTYP == 2) THEN

  ! KTYP=2: equivalent of the old ESLEXTPOL2 (no mask required).

  CALL GSTATS(1131,0)

  !     ** Search through all latitudes within halo region.

  ILSB=MAX(KDGSAG,KYFRSTACTLAT-YDSL%NSLWIDEN)-KFRSTLOFF
  ILFB=MIN(NDGUXG,KYLSTACTLAT +YDSL%NSLWIDES)-KFRSTLOFF

  !     ** If complete latitude present we correct for additional points
  !        required at start/finish for interpolation star.

!$OMP  PARALLEL&
!$OMP& PRIVATE(JGLLOC,JFLD,IST,IEND)

!$OMP DO SCHEDULE(STATIC)
  DO JGLLOC=ILSB,ILFB
    IF (KLOENG(JGLLOC+KFRSTLOFF) == YDSL%NSLONL(JGLLOC)) THEN
      IST =YDSL%NSLOFF(JGLLOC)-1
      IEND=YDSL%NSLOFF(JGLLOC)+NDLUXG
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
    ELSEIF (YDSL%NSLSTA(JGLLOC) <= 0) THEN
      ! b-level modifs below /MJ+GR/
      IST = YDSL%NSLOFF(JGLLOC)-YDSL%NSLSTA(JGLLOC)+1
      DO JFLD=1,KFIXFLD(1)-1
        PB1A(IST,JFLD,1)=PB1A(IST+1,JFLD,1)
      ENDDO
      DO JFLD=KFIXFLD(2)+1,KFLDSLB
        PB1A(IST,JFLD,1)=PB1A(IST+1,JFLD,1)
      ENDDO
    ELSEIF (YDSL%NSLSTA(JGLLOC)+YDSL%NSLONL(JGLLOC)-1 >= NDLUXG &
     & .AND. YDSL%NSLSTA(JGLLOC)<= NDLUXG) THEN
      IEND=YDSL%NSLOFF(JGLLOC)-YDSL%NSLSTA(JGLLOC)+1+NDLUXG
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

ELSEIF (KTYP == 3) THEN

  ! KTYP=3: equivalent of the old ESLEXTPOL1 and ESLEXTPOL1A
  !  (on-demand communications).

  CALL GSTATS(1834,0)

  IF (PRESENT(KMASK2)) KMASK2(1:YDSL%NASLB1)=0
  IF (PRESENT(KMASK3)) KMASK3(1:YDSL%NASLB1)=0

  !     ** Search through all latitudes within halo region.

  ILSB=MAX(KDGSAG,KYFRSTACTLAT-YDSL%NSLWIDEN)-KFRSTLOFF
  ILFB=MIN(NDGUXG,KYLSTACTLAT +YDSL%NSLWIDES)-KFRSTLOFF

  !     ** If complete latitude present we correct for additional points
  !        required at start/finish for interpolation star.

!$OMP  PARALLEL&
!$OMP& PRIVATE(JGLLOC,JFLD,IST,IEND)

!$OMP DO SCHEDULE(STATIC)
  DO JGLLOC=ILSB,ILFB
    IF (KLOENG(JGLLOC+KFRSTLOFF) == YDSL%NSLONL(JGLLOC)) THEN
      IST =YDSL%NSLOFF(JGLLOC)-1
      IEND=YDSL%NSLOFF(JGLLOC)+NDLUXG
      DO JFLD=KFIXFLD(1),KFIXFLD(2)
        PB1A(IST +1,JFLD,1)=PB1A(IST+2 ,JFLD,1)
        PB1A(IEND+1,JFLD,1)=PB1A(IEND,JFLD,1)
        PB1A(IEND+2,JFLD,1)=PB1A(IEND,JFLD,1)
      ENDDO
      IF (PRESENT(KMASK2)) KMASK2(IEND)=1
      IF (PRESENT(KMASK2)) KMASK2(IST+2)=1
      IF (PRESENT(KMASK3)) KMASK3(IEND)=2
      IF (PRESENT(KMASK3)) KMASK3(IST+2)=2
    ELSEIF (YDSL%NSLSTA(JGLLOC) <= 0) THEN
      ! b-level modifs below /MJ+GR/
      IST = YDSL%NSLOFF(JGLLOC)-YDSL%NSLSTA(JGLLOC)+1
      DO JFLD=KFIXFLD(1),KFIXFLD(2)
        PB1A(IST,JFLD,1)=PB1A(IST+1,JFLD,1)
      ENDDO
      IF (PRESENT(KMASK2)) KMASK2(IST+1)=1
      IF (PRESENT(KMASK3)) KMASK3(IST+1)=2
    ELSEIF (YDSL%NSLSTA(JGLLOC)+YDSL%NSLONL(JGLLOC)-1 >= NDLUXG &
     & .AND. YDSL%NSLSTA(JGLLOC)<= NDLUXG) THEN
      IEND=YDSL%NSLOFF(JGLLOC)-YDSL%NSLSTA(JGLLOC)+1+NDLUXG
      DO JFLD=KFIXFLD(1),KFIXFLD(2)
        PB1A(IEND+1,JFLD,1)=PB1A(IEND,JFLD,1)
        PB1A(IEND+2,JFLD,1)=PB1A(IEND,JFLD,1)
      ENDDO
      IF (PRESENT(KMASK2)) KMASK2(IEND)=1
      IF (PRESENT(KMASK3)) KMASK3(IEND)=2
    ENDIF
  ENDDO
!$OMP END DO

!$OMP END PARALLEL

  CALL GSTATS(1834,1)

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESLEXTPOL',1,ZHOOK_HANDLE)
END SUBROUTINE ESLEXTPOL
