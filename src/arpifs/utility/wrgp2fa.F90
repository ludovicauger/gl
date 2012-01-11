SUBROUTINE WRGP2FA(PBUF,CDPREF,KLEV,CDSUFF,KFIELDS,KUNIT)
!  ndistio     : if set to 1, then fields with be written in separate files
!                (1 file/nstrout proc).

!**** *WRGP2FA*  - Write gridpoint fields to *FA* file

!     Purpose.
!     --------
!        To write local gridpoint fields to *FA* file. The file is expected
!        to be opened and close out of this subroutine, which, in counterpart,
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
!        P. Marguinaud 18-May-2010 Write fields in separate files (NDISTIO(1)==1)
!                                  Keep norms output in a single file
!        P. Marguinaud 01-Jan-2011 IO server & misc NDISTIO settings
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMFA    , ONLY : YFAL, YFAI, YFAR, YFAS, YFALRAD, YFAIRAD, YFACLF, &
&                     YFATKE, YFAG, YFAH, YFAO3, YFACPF, YFASPF
USE SURFACE_FIELDS_MIX, ONLY : YSD_VF   ,YSD_VV
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG
USE YOMMP    , ONLY : MYPROC   ,NSTROUT ,NDISTIO, LWRGRIDALLTOALL, LWRGRIDOPENMP, &
                    & LWRGRIDUNSCRAMBLE, L_GATHERV_WRGP
USE YOMCT0   , ONLY : NPROC
USE DIWRGRID_MOD, ONLY : DIWRGRID_SEND, DIWRGRID_RECVX, DIWRGRID_RECV
USE MPL_MODULE, ONLY : MPL_BARRIER, LTHSAFEMPI

USE YOMIO_SERV,     ONLY : IO_SERV_C001
USE YOMIO_SERV_HDR, ONLY : IO_SERV_HDR,           &
                         & NIO_SERV_HDR_TYPE_FLD, &
                         & NIO_SERV_HDR_SIZE

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBUF(NGPTOT,KFIELDS) 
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

REAL(KIND=JPRB), POINTER ::  ZGPG(:,:)
REAL(KIND=JPRB), ALLOCATABLE ::  ZGVALCO(:,:), ZGVALCOG(:,:), ZGPNORM(:,:)

LOGICAL :: LLNBPDG

INTEGER(KIND=JPIM) :: ICH, JROC, JFLD
INTEGER(KIND=JPIM) :: ILNOMA(KFIELDS,1), ILONGD(KFIELDS,1)
INTEGER(KIND=JPIM) :: ILNOMAG(KFIELDS,1), ILONGDG(KFIELDS,1)
INTEGER(KIND=JPIM) :: IMASK(KFIELDS,1), IPTR(1) 
INTEGER(KIND=JPIM) :: INFD(NPROC), IFLDOFF(NPROC)
INTEGER(KIND=JPIM) :: INGRIB, IINBPDG, INBPDG, INBCSP, ISTRON, IPUILA, IDMOPL
INTEGER(KIND=JPIM) :: INFL, IFLDG
INTEGER(KIND=JPIM) :: IOMASTER, ITAG, ISTG, IENDG, IDIMGVAL, IREP

INTEGER(KIND=JPIM) :: IPRIOS
INTEGER(KIND=JPIM) :: IHDRS
LOGICAL            :: LLUSE_IO_SERV
TYPE(IO_SERV_HDR)  :: YLHDR
LOGICAL            :: LLDUMPNORMS

!     ------------------------------------------------------------------

#include "fpgpnorm.intfb.h"
#include "gathflnm.intfb.h"
#include "sumpioh.intfb.h"
#include "io_serv_send.intfb.h"
#include "io_serv_alloc_buf.intfb.h"
#include "io_serv_hdr_nanify.intfb.h"
#include "io_serv_log.intfb.h"
#include "io_serv_sumpioh.intfb.h"
#include "wrdistio.intfb.h"
#include "wrgp2fa_compress.intfb.h"
#include "diwrgridalltoall.intfb.h"
#include "diwrgridunscramble.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRGP2FA',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*    1.    PREPARATIONS
!           ------------

LLUSE_IO_SERV = IO_SERV_C001%NPROC_IO > 0
IHDRS         = NIO_SERV_HDR_SIZE
LLDUMPNORMS   = (.NOT. LLUSE_IO_SERV) .OR. IO_SERV_C001%LDUMPNORMS

IF (LLUSE_IO_SERV) THEN
  IF (IO_SERV_C001%LDBUG) CALL IO_SERV_LOG (IO_SERV_C001, 'wrgp2fa', 1_JPIM)
ENDIF

IOMASTER=1
IDIMGVAL=NGPTOTG+2
IMASK(:,:)=1
IPTR(1)=1
ICH=1

WRITE(NULOUT,FMT='('' '')')

!       2. SETUP DISTRIBUTION AMONG I/O HELPERS
!          ------------------------------------

IF (LLUSE_IO_SERV) THEN
  CALL IO_SERV_SUMPIOH(IO_SERV_C001,NPROC,NSTROUT,KFIELDS,INFD,IFLDOFF,KPRIOS=IPRIOS)
ELSE
  CALL SUMPIOH(NPROC,NSTROUT,KFIELDS,INFD,IFLDOFF)
ENDIF


INFL=INFD(MYPROC)


!    3.    SEND FIELDS TO OTHER IO PROCS, AND RECEIVE MY OWN
!          -------------------------------------------------

IF (LWRGRIDALLTOALL) THEN

  IF (INFL == 0) CALL DIWRGRIDALLTOALL (PBUF, INFD, IFLDOFF, IHDRS)

ELSE IF (LWRGRIDOPENMP) THEN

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

ELSE

  DO JROC=1,NPROC
    IF (INFD(JROC) > 0) THEN
      ISTG=IFLDOFF(JROC)+1
      IENDG=IFLDOFF(JROC)+INFD(JROC)
      CALL DIWRGRID_SEND(JROC,INFD(JROC),PBUF(:,ISTG:IENDG),ICH)
    ENDIF
  ENDDO

ENDIF


IF (INFL > 0) THEN

!    4.    RECEIVE FIELDS & PACK THEM
!          --------------------------

  ALLOCATE(ZGVALCO(IDIMGVAL,INFL))
  ISTG=IFLDOFF(MYPROC)+1
  IENDG=IFLDOFF(MYPROC)+INFL

  IF (LLUSE_IO_SERV) THEN
    CALL IO_SERV_ALLOC_BUF (IO_SERV_C001, ZGPG, IHDRS+NGPTOTG,INFL)
    CALL IO_SERV_HDR_NANIFY (IO_SERV_C001, ZGPG, IHDRS)
  ELSE
    ALLOCATE(ZGPG(NGPTOTG,INFL))
  ENDIF

  IF (LWRGRIDALLTOALL) THEN
    CALL DIWRGRIDALLTOALL (PBUF, INFD, IFLDOFF, IHDRS, ZGPG)
    IF (LWRGRIDUNSCRAMBLE) CALL DIWRGRIDUNSCRAMBLE (ZGPG, IHDRS)
  ELSEIF (LLUSE_IO_SERV) THEN
    CALL DIWRGRID_RECVX(INFL,PBUF(:,ISTG:IENDG),ICH,ZGPG,IHDRS)
  ELSE IF (.NOT. LWRGRIDOPENMP) THEN
    CALL DIWRGRID_RECV(INFL,PBUF(:,ISTG:IENDG),ICH,ZGPG)
  ENDIF

  IF (.NOT. LWRGRIDOPENMP) THEN
    CALL FPGPNORM(ZGPG(IHDRS+1:,:),INFL,NGPTOTG,IMASK(1:INFL,1),ZAVE(1:INFL,1), &
     & ZMIN(1:INFL,1),ZMAX(1:INFL,1),1,NGPTOTG)
  ENDIF

  ILNOMA(1:INFL,1)=0
  ILONGD(1:INFL,1)=0
  CLNOMA(1:INFL,1)=' '
  ZGVALCO(:,:)=0.0_JPRB

  IO_SERV_COMPRESS : IF (LLUSE_IO_SERV) THEN

    DO JFLD = 1,INFL
      IFLDG=IFLDOFF(MYPROC)+JFLD
      YLHDR %NTYPE = NIO_SERV_HDR_TYPE_FLD
      YLHDR %NFILE = IO_SERV_C001%NIO_SERV_FILE
      YLHDR %NFLDS = KFIELDS
      YLHDR %NHDSZ = IHDRS
      YLHDR %NFLSZ = NGPTOTG
      YLHDR %CPREF = CDPREF (IFLDG)
      YLHDR %CSUFF = CDSUFF (IFLDG)
      YLHDR %NLEVL = KLEV (IFLDG)
      YLHDR %LSPEC = .FALSE.
      YLHDR %LGEOP = .FALSE.
      YLHDR %NSIZPK = IDIMGVAL
      CALL SETNBPDG (YLHDR %NNBPDG, YLHDR %LNBPDG, CDSUFF (IFLDG))
      ZGPG(1:IHDRS,JFLD) = TRANSFER (YLHDR, ZGPG(1:IHDRS,JFLD))
    ENDDO
    CALL IO_SERV_SEND (IO_SERV_C001, ZGPG, KPRIOS=IPRIOS)
    ! do not deallocate ZGPG !!

  ELSE IO_SERV_COMPRESS

    DO JFLD=1,INFL
      IFLDG=IFLDOFF(MYPROC)+JFLD

      CALL SETNBPDG (IINBPDG, LLNBPDG, CDSUFF (IFLDG))

      IF (NDISTIO(4) == 0) THEN
        CALL WRGP2FA_COMPRESS (KUNIT, LLNBPDG, IINBPDG, CDPREF (IFLDG), KLEV (IFLDG), CDSUFF (IFLDG), &
                             & ZGPG (IHDRS+1:,JFLD), CLNOMA (JFLD,1), ILNOMA (JFLD,1), ZGVALCO (:,JFLD), &
                             & ILONGD (JFLD,1))
      ENDIF

      IF (NDISTIO(1) == 0) THEN

!      5a    HELPERS SEND TO IOMASTER
!            -------------------------

        IF (NPROC > 1 .AND. MYPROC /= IOMASTER) THEN
          ITAG=IFLDG
          IF (NDISTIO(3) == 0) THEN
            CALL GATHFLNM(0,ITAG,1,1,CLNOMA(JFLD,1),ILNOMA(JFLD,1),ZGVALCO(1,JFLD), &
             & ILONGD(JFLD,1),IMASK(JFLD,1),IDIMGVAL,ZAVE(JFLD,1), &
             & ZMIN(JFLD,1),ZMAX(JFLD,1),.TRUE.,IPTR)
          ENDIF
        ENDIF
      ELSEIF (NDISTIO(1) == 1) THEN

!      5b    HELPERS COMPRESS DATA (NDISTIO(1) == 1)
!            ---------------------

        IF (NDISTIO (2) == 0) THEN
          CALL FAISAN(IREP,KUNIT,CLNOMA(JFLD,1)(1:ILNOMA(JFLD,1)), &
          & ZGVALCO(1,JFLD),ILONGD(JFLD,1))
        ENDIF
      ELSEIF (NDISTIO(1) == 2) THEN
        CALL WRDISTIO (ZGVALCO (:,JFLD), ILONGD(JFLD,1))
      ENDIF

    ENDDO


    DEALLOCATE(ZGPG)

  ENDIF IO_SERV_COMPRESS

ENDIF


!    6.    DISTIO GATHER NORMS FROM NSTROUT PROCS
!          --------------------------------------


IF (LLDUMPNORMS) THEN

  DISTIO: IF ((NPROC > 1) .AND. (LLUSE_IO_SERV .OR. (NDISTIO(1) > 0))) THEN
  
    IOMASTER_DISTIO : IF (INFL > 0 .AND. MYPROC /= IOMASTER) THEN
  
  ! A field is the triplet (ave,min,max); length = 3
  ! Single domain, INFL fields
  
      ALLOCATE(ZGPNORM(3,INFL)) 
      ZGPNORM(1,1:INFL) = ZAVE(1:INFL,1)
      ZGPNORM(2,1:INFL) = ZMIN(1:INFL,1)
      ZGPNORM(3,1:INFL) = ZMAX(1:INFL,1)
  
      ILONGD = 3
      ITAG   = MYPROC
  
  
      IF (NDISTIO(3) == 0) THEN
        CALL GATHFLNM(0,ITAG,INFL,1,CLNOMA(1,1),ILNOMA(1,1),ZGPNORM(1,1), &
           & ILONGD(1,1),IMASK(1,1),3,ZAVE(1,1), &
           & ZMIN(1,1),ZMAX(1,1),.FALSE.,IPTR)
      ENDIF
  
      DEALLOCATE(ZGPNORM)
  
  
    ELSEIF (MYPROC == IOMASTER) THEN IOMASTER_DISTIO
  
      DO JROC=1,NPROC
  
        IF (INFD(JROC) == 0) CYCLE
  
        IF (NPROC > 1 .AND. JROC /= IOMASTER) THEN
  
          ALLOCATE(ZGPNORM(3,INFD(JROC))) 
  
          ITAG = JROC
  
          IF (NDISTIO(3) == 0) THEN
  
            CALL GATHFLNM(1,ITAG,INFD(JROC),1,CLNOMAG(IFLDOFF(JROC)+1,1), &
            & ILNOMAG(IFLDOFF(JROC)+1,1),ZGPNORM(1,1),ILONGDG(IFLDOFF(JROC)+1,1), &
            & IMASK(IFLDOFF(JROC)+1,1),3,ZAVEG(IFLDOFF(JROC)+1,1),ZMING(IFLDOFF(JROC)+1,1), &
            & ZMAXG(IFLDOFF(JROC)+1,1),.FALSE.,IPTR)
  
            DO JFLD = 1, INFD(JROC)
              ZAVEG(IFLDOFF(JROC)+JFLD,1) = ZGPNORM(1,JFLD)
              ZMING(IFLDOFF(JROC)+JFLD,1) = ZGPNORM(2,JFLD)
              ZMAXG(IFLDOFF(JROC)+JFLD,1) = ZGPNORM(3,JFLD)
            ENDDO
  
          ENDIF
  
          DEALLOCATE(ZGPNORM)
  
        ENDIF
  
      ENDDO
  
    ENDIF IOMASTER_DISTIO
  
  ENDIF DISTIO

ENDIF



!    7.    IOMASTER GATHERS & WRITES FIELDS
!          --------------------------------

IO_SERV_WRITE : IF (.NOT. LLUSE_IO_SERV) THEN

  IF ((MYPROC == IOMASTER) .AND. (NDISTIO(1) == 0)) THEN
    ALLOCATE(ZGVALCOG(IDIMGVAL,1))
    DO JROC=1,NPROC
      DO JFLD=1,INFD(JROC)
        IFLDG=IFLDOFF(JROC)+JFLD
        IF (NPROC > 1 .AND. JROC /= IOMASTER) THEN
          ITAG=IFLDG
    
          IF (NDISTIO(3) == 0) THEN
            CALL GATHFLNM(1,ITAG,1,1,CLNOMAG(IFLDG,1), &
            & ILNOMAG(IFLDG,1),ZGVALCOG,ILONGDG(IFLDG,1), &
            & IMASK(IFLDG,1),IDIMGVAL,ZAVEG(IFLDG,1),ZMING(IFLDG,1), &
            & ZMAXG(IFLDG,1),.TRUE.,IPTR)
          ENDIF
  
          IF (NDISTIO(2) == 0) THEN
            CALL FAISAN(IREP,KUNIT,CLNOMAG(IFLDG,1)(1:ILNOMAG(IFLDG,1)), &
            & ZGVALCOG,ILONGDG(IFLDG,1))
          ENDIF
        ELSE
          IF (NDISTIO(2) == 0) THEN
            CALL FAISAN(IREP,KUNIT,CLNOMA(JFLD,1)(1:ILNOMA(JFLD,1)), &
            & ZGVALCO(1,JFLD),ILONGD(JFLD,1))
          ENDIF
        ENDIF
      ENDDO
    ENDDO
    DEALLOCATE(ZGVALCOG)
  ENDIF

ENDIF IO_SERV_WRITE


!    8.     IOMASTER DUMPS OUT NORMS
!           ------------------------

IF ((MYPROC == IOMASTER) .AND. LLDUMPNORMS) THEN
  IF (NDISTIO(3) == 0) THEN
    DO JFLD=1,INFD(MYPROC)
      IFLDG = IFLDOFF(MYPROC)+JFLD
      ZAVEG(IFLDG,1)   = ZAVE(JFLD,1)
      ZMING(IFLDG,1)   = ZMIN(JFLD,1)
      ZMAXG(IFLDG,1)   = ZMAX(JFLD,1)
      CLNOMAG(IFLDG,1) = CLNOMA(JFLD,1)
      ILNOMAG(IFLDG,1) = ILNOMA(JFLD,1)
    ENDDO
    WRITE(NULOUT,FMT='(''GPNORMS OF FIELDS TO BE WRITTEN OUT ON FILE :'')')
    WRITE(NULOUT,FMT='(29X,3(6X,A7,9X))')'AVERAGE','MINIMUM','MAXIMUM'
    DO IFLDG = 1, KFIELDS
      CLPRINT=CLNOMAG(IFLDG,1)(1:ILNOMAG(IFLDG,1))//' '
      WRITE(NULOUT,FMT='(1X, A16,'' : '',3(E21.15,1X))') CLPRINT,&
      & ZAVEG(IFLDG,1),ZMING(IFLDG,1),ZMAXG(IFLDG,1)  
    ENDDO
  ENDIF
ENDIF

IF(INFL > 0) THEN
  DEALLOCATE(ZGVALCO)
ENDIF

IF (LLUSE_IO_SERV) THEN
  IF (IO_SERV_C001%LDBUG) CALL IO_SERV_LOG (IO_SERV_C001, 'wrgp2fa', 2_JPIM)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRGP2FA',1,ZHOOK_HANDLE)

CONTAINS


SUBROUTINE SETNBPDG (KINBPDG, LDNBPDG, CDSUFFIX)
INTEGER (KIND=JPIM), INTENT (OUT) :: KINBPDG
LOGICAL,             INTENT (OUT) :: LDNBPDG
CHARACTER(LEN=*),    INTENT (IN)  :: CDSUFFIX

REAL (KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK ('WRGP2FA:SETNBPDG',0,ZHOOK_HANDLE)

LDNBPDG=.FALSE.
IF (CDSUFFIX == 'NEBULOSI.TOT') THEN
  KINBPDG=4
  LDNBPDG=.TRUE.
ELSEIF (CDSUFFIX == 'HUMILIQU.TOT') THEN
  KINBPDG=10
  LDNBPDG=.TRUE.
ELSEIF (CDSUFFIX == 'HUMISOLI.TOT') THEN
  KINBPDG=10
  LDNBPDG=.TRUE.
ELSEIF (CDSUFFIX == YFAL%CLNAME(1:12) .AND. YFAL%NBITS > 0) THEN
  KINBPDG=YFAL%NBITS
  LDNBPDG=.TRUE.
ELSEIF (CDSUFFIX == YFAI%CLNAME(1:12) .AND. YFAI%NBITS > 0) THEN
  KINBPDG=YFAI%NBITS
  LDNBPDG=.TRUE.
ELSEIF (CDSUFFIX == YFALRAD%CLNAME(1:12) .AND. YFALRAD%NBITS > 0) THEN
  KINBPDG=YFALRAD%NBITS
  LDNBPDG=.TRUE.
ELSEIF (CDSUFFIX == YFAIRAD%CLNAME(1:12) .AND. YFAIRAD%NBITS > 0) THEN
  KINBPDG=YFAIRAD%NBITS
  LDNBPDG=.TRUE.
ELSEIF (CDSUFF(IFLDG) == YFACLF%CLNAME(1:12) .AND. YFACLF%NBITS > 0) THEN
  KINBPDG=YFACLF%NBITS
  LDNBPDG=.TRUE.
ELSEIF (CDSUFFIX == YFAR%CLNAME(1:12) .AND. YFAR%NBITS > 0) THEN
  KINBPDG=YFAR%NBITS
  LDNBPDG=.TRUE.
ELSEIF (CDSUFFIX == YFAS%CLNAME(1:12) .AND. YFAS%NBITS > 0) THEN
  KINBPDG=YFAS%NBITS
  LDNBPDG=.TRUE.
ELSEIF (CDSUFF(IFLDG) == YFAG%CLNAME(1:12) .AND. YFAG%NBITS > 0) THEN
  KINBPDG=YFAG%NBITS
  LDNBPDG=.TRUE.
ELSEIF (CDSUFF(IFLDG) == YFAH%CLNAME(1:12) .AND. YFAH%NBITS > 0) THEN
  KINBPDG=YFAH%NBITS
  LDNBPDG=.TRUE.
ELSEIF (CDSUFF(IFLDG) == YFATKE%CLNAME(1:12) .AND. YFATKE%NBITS > 0) THEN
  KINBPDG=YFATKE%NBITS
  LDNBPDG=.TRUE.
ELSEIF (CDSUFF(IFLDG) == YFAO3%CLNAME(1:12) .AND. YFAO3%NBITS > 0) THEN
  KINBPDG=YFAO3%NBITS
  LDNBPDG=.TRUE.
ELSEIF (CDSUFF(IFLDG) == YFACPF%CLNAME(1:12) .AND. YFACPF%NBITS > 0) THEN
  KINBPDG=YFACPF%NBITS
  LDNBPDG=.TRUE.
ELSEIF (CDSUFF(IFLDG) == YFASPF%CLNAME(1:12) .AND. YFASPF%NBITS > 0) THEN
  KINBPDG=YFASPF%NBITS
  LDNBPDG=.TRUE.
ELSEIF (CDSUFFIX == YSD_VF%YZ0F%CNAME(5:)) THEN
  KINBPDG=64
  LDNBPDG=.TRUE.
ELSEIF (CDSUFFIX == YSD_VF%YZ0RLF%CNAME(5:)) THEN
  KINBPDG=64
  LDNBPDG=.TRUE.
ELSEIF (CDSUFFIX == YSD_VV%YZ0H%CNAME(5:)) THEN
  KINBPDG=64
  LDNBPDG=.TRUE.
ENDIF

IF (LHOOK) CALL DR_HOOK ('WRGP2FA:SETNBPDG',1,ZHOOK_HANDLE)

END SUBROUTINE SETNBPDG

END SUBROUTINE WRGP2FA  

