SUBROUTINE WRGP2FA(PBUF,CDPREF,KLEV,CDSUFF,KFIELDS,KUNIT)

!**** *WRGP2FA*  - Write gridpoint fields to *FA* file

!     Purpose.
!     --------
!        To write local gridpoint fields to *FA* file. The file is expected
!        to be opened and closed out of this subroutine, which, in counterpart,
!        handles the communications.

!**   Interface.
!     ----------
!        *CALL* *WRGP2FA*

!        Explicit arguments :
!        --------------------

!            PBUF    : gridpoint fields
!            CDPREF  : prefix of gridpoint field names to write
!            KLEV    : level  of gridpoint field names to write
!            CDSUFF  : suffix of gridpoint field names to write
!            KFIELDS : number of gridpoint fields in array
!            KUNIT   : file logical unit number 

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           FA routines
!           Processor communication routines
!           DISGRID

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!         RYAD EL KHATIB *METEO-FRANCE*

!     Modifications.
!     --------------
!        ORIGINAL : 01-0130 from RDPXFA
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        F.Bouyssel    05-11-09 Modifications for cloud fields
!        R. El Khatib 12-Mar-2010 Distribute bunches of fields
!                                 + partial merge with wrmlppa
!        O. Vignes    08-Jun-2010 Merged send/recv loops, OpenMP,
!                                 GATHERV (after S. Saarinen)
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMFA    , ONLY : YFAL, YFAI, YFAR, YFAS, YFALRAD, YFAIRAD, YFACLF, &
&                     YFATKE, YFAG, YFAH, YFAO3, YFACPF, YFASPF 
USE SURFACE_FIELDS_MIX, ONLY : YSD_VF   ,YSD_VV
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG
USE YOMMP    , ONLY : MYPROC   ,NSTROUT ,L_GATHERV_WRGP
USE YOMCT0   , ONLY : NPROC
USE DIWRGRID_MOD, ONLY : DIWRGRID_SEND, DIWRGRID_RECV
USE MPL_MODULE, ONLY : MPL_BARRIER, LTHSAFEMPI

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PBUF(NGPTOT,KFIELDS) 
CHARACTER(LEN=*)  ,INTENT(IN)    :: CDPREF(KFIELDS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV(KFIELDS) 
CHARACTER(LEN=*)  ,INTENT(IN)    :: CDSUFF(KFIELDS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KUNIT 

!     ------------------------------------------------------------------

!     INFD   : number of fields in the current chunk for each processor
!     INFL   : number of fields in the current chunk for myproc
!     IFLDOFF: fields offset after distribution among NSTROUT proc, for each processor

CHARACTER(LEN=16) :: CLNOMA(KFIELDS,1), CLPRINT, CLNOMAG(KFIELDS,1)

REAL(KIND=JPRB) :: ZAVE(KFIELDS,1), ZMIN(KFIELDS,1), ZMAX(KFIELDS,1)
REAL(KIND=JPRB) :: ZAVEG(KFIELDS,1), ZMING(KFIELDS,1), ZMAXG(KFIELDS,1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

REAL(KIND=JPRB), ALLOCATABLE ::  ZGPG(:,:), ZGVALCO(:,:), ZGVALCOG(:,:)

LOGICAL :: LLNBPDG

INTEGER(KIND=JPIM) :: ICH, JROC, JFLD
INTEGER(KIND=JPIM) :: ILNOMA(KFIELDS,1), ILONGD(KFIELDS,1)
INTEGER(KIND=JPIM) :: ILNOMAG(KFIELDS,1), ILONGDG(KFIELDS,1)
INTEGER(KIND=JPIM) :: IMASK(KFIELDS,1), IPTR(1) 
INTEGER(KIND=JPIM) :: INFD(NPROC), IFLDOFF(NPROC)
INTEGER(KIND=JPIM) :: INGRIB, IINBPDG, INBPDG, INBCSP, ISTRON, IPUILA, IDMOPL
INTEGER(KIND=JPIM) :: INFL, IFLDG
INTEGER(KIND=JPIM) :: IOMASTER, ITAG, ISTG, IENDG, IDIMGVAL, IREP
INTEGER(KIND=JPIM) :: INGRIB0=0

!     ------------------------------------------------------------------

#include "fpgpnorm.intfb.h"
#include "gathflnm.intfb.h"
#include "sumpioh.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRGP2FA',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*    1.    PREPARATIONS
!           ------------

IOMASTER=1
IDIMGVAL=NGPTOTG+2
IMASK(:,:)=1
IPTR(1)=1
ICH=1

WRITE(NULOUT,FMT='('' '')')

!       2. SETUP DISTRIBUTION AMONG I/O HELPERS
!          ------------------------------------

CALL SUMPIOH(KFIELDS,NPROC,NSTROUT,INFD,IFLDOFF,KAVOID=IOMASTER)
INFL=INFD(MYPROC)
IF (INFL > 0) THEN
  ALLOCATE(ZGPG(NGPTOTG,INFL))
  ALLOCATE(ZGVALCO(IDIMGVAL,INFL))
ENDIF


!    3.    SEND FIELDS TO OTHER IO PROCS, AND RECEIVE MY OWN
!          -------------------------------------------------

!$OMP PARALLEL PRIVATE(JROC,ISTG,IENDG) IF (LTHSAFEMPI)
!$OMP DO SCHEDULE(STATIC,1)
DO JROC=1,NPROC
  IF (INFD(JROC) > 0) THEN
    ISTG=IFLDOFF(JROC)+1
    IENDG=IFLDOFF(JROC)+INFD(JROC)
    IF (JROC /= MYPROC) THEN
      CALL DIWRGRID_SEND(JROC,INFD(JROC),PBUF(:,ISTG:IENDG),ICH, &
       &                 LD_GATHERV=L_GATHERV_WRGP)
    ELSE
      CALL DIWRGRID_RECV(INFL,PBUF(:,ISTG:IENDG),ICH,ZGPG, &
       &                 LD_GATHERV=L_GATHERV_WRGP)
      CALL FPGPNORM(ZGPG,INFL,NGPTOTG,IMASK(1:INFL,1),ZAVE(1:INFL,1), &
       &            ZMIN(1:INFL,1),ZMAX(1:INFL,1),1,NGPTOTG)
    ENDIF
  ENDIF
ENDDO
!$OMP END DO
!$OMP END PARALLEL

IF (INFL > 0) THEN

!    4.    PACK FIELDS RECEIVED ABOVE
!          --------------------------

  ILNOMA(1:INFL,1)=0
  ILONGD(1:INFL,1)=0
  CLNOMA(1:INFL,1)=' '
  ZGVALCO(:,:)=0.0_JPRB
  DO JFLD=1,INFL
    IFLDG=IFLDOFF(MYPROC)+JFLD
    LLNBPDG=.FALSE.
    IF (CDSUFF(IFLDG) == 'NEBULOSI.TOT') THEN
      IINBPDG=4
      LLNBPDG=.TRUE.
    ELSEIF (CDSUFF(IFLDG) == 'HUMILIQU.TOT') THEN
      IINBPDG=10
      LLNBPDG=.TRUE.
    ELSEIF (CDSUFF(IFLDG) == 'HUMISOLI.TOT') THEN
      IINBPDG=10
      LLNBPDG=.TRUE.
    ELSEIF (CDSUFF(IFLDG) == YFAL%CLNAME(1:12) .AND. YFAL%NBITS > 0) THEN
      IINBPDG=YFAL%NBITS
      LLNBPDG=.TRUE.
    ELSEIF (CDSUFF(IFLDG) == YFAI%CLNAME(1:12) .AND. YFAI%NBITS > 0) THEN
      IINBPDG=YFAI%NBITS
      LLNBPDG=.TRUE.
    ELSEIF (CDSUFF(IFLDG) == YFALRAD%CLNAME(1:12) .AND. YFALRAD%NBITS > 0) THEN
      IINBPDG=YFALRAD%NBITS
      LLNBPDG=.TRUE.
    ELSEIF (CDSUFF(IFLDG) == YFAIRAD%CLNAME(1:12) .AND. YFAIRAD%NBITS > 0) THEN
      IINBPDG=YFAIRAD%NBITS
      LLNBPDG=.TRUE.
    ELSEIF (CDSUFF(IFLDG) == YFACLF%CLNAME(1:12) .AND. YFACLF%NBITS > 0) THEN
      IINBPDG=YFACLF%NBITS
      LLNBPDG=.TRUE.
    ELSEIF (CDSUFF(IFLDG) == YFAR%CLNAME(1:12) .AND. YFAR%NBITS > 0) THEN
      IINBPDG=YFAR%NBITS
      LLNBPDG=.TRUE.
    ELSEIF (CDSUFF(IFLDG) == YFAS%CLNAME(1:12) .AND. YFAS%NBITS > 0) THEN
      IINBPDG=YFAS%NBITS
      LLNBPDG=.TRUE.
    ELSEIF (CDSUFF(IFLDG) == YFAG%CLNAME(1:12) .AND. YFAG%NBITS > 0) THEN
      IINBPDG=YFAG%NBITS
      LLNBPDG=.TRUE.
    ELSEIF (CDSUFF(IFLDG) == YFAH%CLNAME(1:12) .AND. YFAH%NBITS > 0) THEN
      IINBPDG=YFAH%NBITS
      LLNBPDG=.TRUE.
    ELSEIF (CDSUFF(IFLDG) == YFATKE%CLNAME(1:12) .AND. YFATKE%NBITS > 0) THEN
      IINBPDG=YFATKE%NBITS
      LLNBPDG=.TRUE.
    ELSEIF (CDSUFF(IFLDG) == YFAO3%CLNAME(1:12) .AND. YFAO3%NBITS > 0) THEN
      IINBPDG=YFAO3%NBITS
      LLNBPDG=.TRUE.
    ELSEIF (CDSUFF(IFLDG) == YFACPF%CLNAME(1:12) .AND. YFACPF%NBITS > 0) THEN
      IINBPDG=YFACPF%NBITS
      LLNBPDG=.TRUE.
    ELSEIF (CDSUFF(IFLDG) == YFASPF%CLNAME(1:12) .AND. YFASPF%NBITS > 0) THEN
      IINBPDG=YFASPF%NBITS
      LLNBPDG=.TRUE.
    ELSEIF (CDSUFF(IFLDG) == YSD_VF%YZ0F%CNAME(5:)) THEN
      IINBPDG=64
      LLNBPDG=.TRUE.
    ELSEIF (CDSUFF(IFLDG) == YSD_VF%YZ0RLF%CNAME(5:)) THEN
      IINBPDG=64
      LLNBPDG=.TRUE.
    ELSEIF (CDSUFF(IFLDG) == YSD_VV%YZ0H%CNAME(5:)) THEN
      IINBPDG=64
      LLNBPDG=.TRUE.
    ENDIF
    IF (LLNBPDG) THEN
      CALL FAVEUR(IREP,KUNIT,INGRIB,INBPDG, INBCSP,ISTRON,IPUILA,IDMOPL)
      IF (IINBPDG == 64) THEN
        CALL FAGOTE(IREP,KUNIT,INGRIB0,INBPDG, INBCSP,ISTRON,IPUILA,IDMOPL)
      ELSE
        CALL FAGOTE(IREP,KUNIT,INGRIB, IINBPDG,INBCSP,ISTRON,IPUILA,IDMOPL)
      ENDIF
    ENDIF
    CALL FACOND(IREP,KUNIT,CDPREF(IFLDG),KLEV(IFLDG),CDSUFF(IFLDG), &
     & ZGPG(1,JFLD),.FALSE.,CLNOMA(JFLD,1),ILNOMA(JFLD,1),ZGVALCO(1,JFLD), &
     & ILONGD(JFLD,1))  
    IF (LLNBPDG) THEN
      CALL FAGOTE(IREP,KUNIT,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL)
    ENDIF

!    5.    HELPERS SEND TO IOMASTER
!          -------------------------

    IF (NPROC > 1 .AND. MYPROC /= IOMASTER) THEN
      ITAG=IFLDG
      CALL GATHFLNM(0,ITAG,1,1,CLNOMA(JFLD,1),ILNOMA(JFLD,1),ZGVALCO(1,JFLD), &
       & ILONGD(JFLD,1),IMASK(JFLD,1),IDIMGVAL,ZAVE(JFLD,1), &
       & ZMIN(JFLD,1),ZMAX(JFLD,1),.TRUE.,IPTR)
    ENDIF

  ENDDO
  DEALLOCATE(ZGPG)

ENDIF

!    6.    IOMASTER GATHERS & WRITES FIELDS
!          --------------------------------

IF (MYPROC == IOMASTER) THEN
  ALLOCATE(ZGVALCOG(IDIMGVAL,1))
  WRITE(NULOUT,FMT='(''GPNORMS OF FIELDS TO BE WRITTEN OUT ON FILE :'')')
  WRITE(NULOUT,FMT='(29X,3(6X,A7,9X))')'AVERAGE','MINIMUM','MAXIMUM'
  DO JROC=1,NPROC
    DO JFLD=1,INFD(JROC)
      IFLDG=IFLDOFF(JROC)+JFLD
      IF (NPROC > 1 .AND. JROC /= IOMASTER) THEN
        ITAG=IFLDG
        CALL GATHFLNM(1,ITAG,1,1,CLNOMAG(IFLDG,1), &
        & ILNOMAG(IFLDG,1),ZGVALCOG,ILONGDG(IFLDG,1), &
        & IMASK(IFLDG,1),IDIMGVAL,ZAVEG(IFLDG,1),ZMING(IFLDG,1), &
        & ZMAXG(IFLDG,1),.TRUE.,IPTR)
        CALL FAISAN(IREP,KUNIT,CLNOMAG(IFLDG,1)(1:ILNOMAG(IFLDG,1)), &
        & ZGVALCOG,ILONGDG(IFLDG,1))
        CLPRINT=CLNOMAG(IFLDG,1)(1:ILNOMAG(IFLDG,1))//' '
        WRITE(NULOUT,FMT='(1X, A16,'' : '',3(E21.15,1X))') CLPRINT,&
         & ZAVEG(IFLDG,1),ZMING(IFLDG,1),ZMAXG(IFLDG,1)  
      ELSE
        CALL FAISAN(IREP,KUNIT,CLNOMA(JFLD,1)(1:ILNOMA(JFLD,1)), &
        & ZGVALCO(1,JFLD),ILONGD(JFLD,1))
        CLPRINT=CLNOMA(JFLD,1)(1:ILNOMA(JFLD,1))//' '
        WRITE(NULOUT,FMT='(1X, A16,'' : '',3(E21.15,1X))') CLPRINT,&
         & ZAVE(JFLD,1),ZMIN(JFLD,1),ZMAX(JFLD,1)  
      ENDIF
    ENDDO
  ENDDO
  DEALLOCATE(ZGVALCOG)
ENDIF

IF(INFL > 0) THEN
  DEALLOCATE(ZGVALCO)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRGP2FA',1,ZHOOK_HANDLE)
END SUBROUTINE WRGP2FA
