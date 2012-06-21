#ifdef DEBUG
#define OBSAR(x) array_bounds_db(POBSAR,KSIZE,x,__FILE__,__LINE__)
#else
#define OBSAR POBSAR
#endif
SUBROUTINE ECMA2ODB(KPOOLNO,POBSAR,KSIZE)
#include "tsmbkind.h"

USE YOMDB
USE YOMCT0B, ONLY : LECMWF
USE YOMVNMB , ONLY : NVNUMB
USE YOMCMHDR
USE YOMCMBDY
USE YOMCMA
USE YOMCOCTP
USE YOMCMA, ONLY : NMXUPD
IMPLICIT NONE  
INTERFACE
#include "getatdb.h"
#include "create_statid.h"
#include "uniquenumdb.h"
#include "abortdb.h"
#include "putatdb.h"
END INTERFACE
!-- please look at ddl/CMA.inc, too
INTEGER_M, PARAMETER :: bit_other  =  0 ! bit#0 for non-categorized variable no.
INTEGER_M, PARAMETER :: bit_ps     =  1 ! surface pressure
INTEGER_M, PARAMETER :: bit_wind   =  2 ! wind-components
INTEGER_M, PARAMETER :: bit_t      =  3 ! temperature
INTEGER_M, PARAMETER :: bit_z      =  4 ! geopotential
INTEGER_M, PARAMETER :: bit_rh     =  5 ! relative humidity
INTEGER_M, PARAMETER :: bit_q      =  6 ! specific humidity
INTEGER_M, PARAMETER :: bit_obs2m  =  7 ! 2m observations
INTEGER_M, PARAMETER :: bit_snow   =  8 ! snow obs.
INTEGER_M, PARAMETER :: bit_rain   =  9 ! rain (liquid/solid)
INTEGER_M, PARAMETER :: bit_brtemp = 10 ! brightness temperature
INTEGER_M, PARAMETER :: bit_rawrad = 11 ! raw radiance
INTEGER_M, PARAMETER :: bit_ozone  = 12 ! ozone
INTEGER_M, PARAMETER :: bit_dz     = 13 ! thickness
INTEGER_M, PARAMETER :: bit_pwc    = 14 ! pwc
INTEGER_M, PARAMETER :: bit_time   = 15 ! time period (of rain etc.)

INTEGER_M, INTENT(IN)  :: KPOOLNO, KSIZE
REAL_B,    INTENT(IN)  :: POBSAR(KSIZE)
INTEGER_M, PARAMETER   :: JPHDR  = 9
INTEGER_M :: ICDTHDR(JPHDR)
INTEGER_M, PARAMETER   :: JPSLEV = 3
INTEGER_M :: ICDTSLEV(JPSLEV)
INTEGER_M, PARAMETER   :: JPMLEV = 3
INTEGER_M :: ICDTMLEV(JPMLEV)
INTEGER_M :: ICNTLEN(JPMLEV)
INTEGER_M, PARAMETER   :: JPRED  = 3
INTEGER_M :: ICDTPRED(JPRED)
INTEGER_M, PARAMETER   :: JPBODY = 4
INTEGER_M :: ICDTBODY(JPBODY)
INTEGER_M, ALLOCATABLE :: IPTR(:), ILEV(:)
INTEGER_M, ALLOCATABLE :: IOBSTYPE(:), ICODETYPE(:)
INTEGER_M, ALLOCATABLE :: ICOUNT(:), ITYPOB(:)
INTEGER_M, ALLOCATABLE :: IDATOB(:), ITIMOB(:)
INTEGER_M :: I, J, JLEV, JUP, JS, ITYPE, IADDR, IOFF, IPOINT
INTEGER_M :: IRLEN, IHLEN, IBLEN, IREP, ILEN, IVARNO
INTEGER_M :: IMINCDT, IMAXCDT, IMULT, IOBT, ICDT, INSAT
INTEGER_M :: INFO(3), ICNT, IVERTCO, NUMLEV
INTEGER_M :: MINVARNO, MAXVARNO, IBIT, IVARNO_PRESENCE
INTEGER_M :: ICMRLN, ICMFHL, ICMRBLN, ICMFBL, IUPD, maxlev
INTEGER_M, allocatable :: IVARNO_BIT(:)
REAL_B, allocatable :: press(:,:)
!INTEGER_M :: IHH, IMM, ISS
#ifdef DEBUG
REAL_B, external :: array_bounds_db
#endif
CHARACTER(LEN=8) :: CLSTATID
INTEGER_M, ALLOCATABLE :: ISTATID(:)
REAL_B :: RAD2DEG, ZARG, ZU, ZV, ZFORCE, ZDIR, ZVALUE
LOGICAL :: LLSATOB, LLSCATT
RAD2DEG(ZARG) = 57.295779513082323_JPRB * ZARG
!RAD2DEG(ZARG) = RDEGREE * ZARG

#include "openmp_obs.h"

!-- Prepare --
ICMRLN = NCMRLN
INFO(:) = 0

IMINCDT = 0
IMULT = LOG10(REAL(MAX(1,2**NCDTOC - 1),JPRB)) + 1
IMULT = 10**IMULT
IMAXCDT = IMULT * 100
IMULT = 100
ICDTHDR(:) = (/&
    NGTHRB*IMULT + NSATEM,&
    NGTHR1*IMULT + NSATEM,&
    NGTHR2*IMULT + NSATEM,&
    0*IMULT + NSATOB,&
    0*IMULT + NSCATT,&
    NSSMI*IMULT + NSATEM,&
    NSTRO3*IMULT + NSATEM,&
    NSTOVS*IMULT + NSATEM,&
    NSTMCD*IMULT + NSATEM&
    /)

ICDTSLEV(:) = (/&
    NGTHR1*IMULT + NSATEM,&
    NGTHR2*IMULT + NSATEM,&
    NSSMI*IMULT + NSATEM&
    /)

ICDTMLEV(:) = (/&
    NGTHR1*IMULT + NSATEM,&
    NGTHR2*IMULT + NSATEM,&
    NSSMI*IMULT + NSATEM&
    /)

ICNTLEN(:) = (/&
    NO1DVLV,&
    NO1DVLV,&
    NO1DVLVS&
    /)

ICDTPRED(:) = (/&
    NGTHRB*IMULT + NSATEM,&
    NGTHR1*IMULT + NSATEM,&
    NGTHR2*IMULT + NSATEM&
    /)

ICDTBODY(:) = (/&
    NGTHR1*IMULT + NSATEM,&
    NGTHR2*IMULT + NSATEM,&
    0*IMULT + NSCATT,&
    NSSMI*IMULT + NSATEM&
    /)

IREP = 0
IOFF = 0
DO WHILE (IOFF < KSIZE)
  if (abs(POBSAR(IOFF+ICMRLN)) > 20000) goto 111
  IREP  = IREP + 1
  IRLEN = OBSAR(IOFF+ICMRLN)
  IOFF  = IOFF + IRLEN
ENDDO
111 continue

!-- Allocate --
ALLOCATE(IPTR(IREP))
ALLOCATE(ILEV(IREP))
ALLOCATE(IOBSTYPE(IREP))
ALLOCATE(ICODETYPE(IREP))
ALLOCATE(IDATOB(IREP))
ALLOCATE(ITIMOB(IREP))
ALLOCATE(ITYPOB(IREP))

!-- Setup ROBSAR pointers --
IOFF = 0
DO J=1,IREP
  IPTR(J) = IOFF
  IRLEN = OBSAR(IOFF+ICMRLN)
  IOFF  = IOFF + IRLEN
ENDDO

!-- Cross-check dates & create IDATOB/ITIMOB-arrays --
DO J=1,IREP
  IOFF = IPTR(J)
  IDATOB(J) = OBSAR(IOFF+NCMDAT)
  ITIMOB(J) = OBSAR(IOFF+NCMETM)
ENDDO

!DO J=1,IREP
!  IF (MOD(ITIMOB(J),100) == 60) THEN
!    ISS = 00
!    IMM = MOD(ITIMOB(J)/100,100) + 1
!    IHH = ITIMOB(J)/10000
!    IF (IMM == 60) THEN
!      IMM = 00
!      IHH = IHH + 1
!    ENDIF
!    ITIMOB(J) = IHH*10000 + IMM*100 + ISS
!  ENDIF
!ENDDO

!-- Handle obscode counts --
DO J=1,IREP
  IOFF = IPTR(J)
  ITYPE = OBSAR(IOFF+NCMOTP)
  IOBSTYPE(J) = ITYPE
  ITYPE = OBSAR(IOFF+NCMOCH)
  ITYPE = IBITS(ITYPE,NCDTBP,NCDTOC)
  ICODETYPE(J) = ITYPE
  ITYPE = ICODETYPE(J) * IMULT + IOBSTYPE(J)
  ITYPOB(J) = ITYPE
  ILEV(J) = OBSAR(IOFF+NCMNLV)
ENDDO

ALLOCATE(ICOUNT(IMINCDT:IMAXCDT))
ICOUNT(:) = 0

!-- Header: Get STATID --
ALLOCATE(ISTATID(IREP))
INFO(1) = IREP
INFO(2) = KPOOLNO
CALL GETATDB('@HDR', -1, INFO, 2)
IADDR = 0
DO J=1,IREP
  IOFF = IPTR(J)
  DO JS=1,8
    CLSTATID(JS:JS) = CHAR(INT(OBSAR(IOFF+NCMSID+JS-1)))
  ENDDO
  IADDR = IADDR + 1
  ROBHDR(IADDR,MDBSID)=TRANSFER(CLSTATID,ROBHDR(IADDR,MDBSID)) ! string:statid@hdr
  CALL CREATE_STATID(CLSTATID,ISTATID(J))
ENDDO

IADDR = 0
DO J=1,IREP
  IADDR = IADDR + 1
  ROBHDR(IADDR,MDB_IDENT_AT_HDR) = ISTATID(J)
ENDDO

!-- Count effective no. of pressure/geopotential heights
maxlev = maxval(ILEV(:))
allocate(press(2,maxlev))

IADDR = 0
DO J=1,IREP
  IOFF = IPTR(J)
  IHLEN = OBSAR(IOFF+NCMHLN)
  IBLEN = OBSAR(IOFF+NCMBLN)
  ICNT = 0
  DO JLEV=1,ILEV(J)
    IOFF = IPTR(J)+IHLEN+(JLEV-1)*IBLEN
    IVARNO  = OBSAR(IOFF+NCMVNM)
    IVERTCO = OBSAR(IOFF+NCMVCO)
    ZVALUE  = OBSAR(IOFF+NCMPPP)
    IF (    IVARNO  /= NVNUMB( 47) .AND. &  ! Surface pressure
        abs(ZVALUE) /= abs(MDIDB)  .AND. &
           (IVERTCO == 1 .OR. IVERTCO == 2)) THEN
      ICNT = ICNT + 1
      PRESS(1,ICNT) = ZVALUE
      PRESS(2,ICNT) = IVERTCO
    ENDIF
  ENDDO
  CALL UNIQUENUMDB(PRESS, size(press,dim=1), 2, ICNT, NUMLEV)
  IADDR = IADDR + 1
  ROBHDR(IADDR,MDB_NUMLEV_AT_HDR) = NUMLEV
ENDDO

deallocate(press)

!-- Header: Count satellites --
INSAT = 0
IADDR = 0
DO J=1,IREP
  IADDR = IADDR + 1
  ITYPE = ITYPOB(J)
  IF (ITYPOB(J) == NGTHRB*IMULT + NSATEM) THEN
    ICOUNT(ITYPE) = ICOUNT(ITYPE) + 1
    INSAT = INSAT + 1
    ROBHDR(IADDR,MLNK_HDR2SAT(2)) = 1
  ELSE IF (ITYPOB(J) == NGTHR1*IMULT + NSATEM&
      .OR. ITYPOB(J) == NGTHR2*IMULT + NSATEM) THEN
    ICOUNT(ITYPE) = ICOUNT(ITYPE) + 1
    INSAT = INSAT + 1
    ROBHDR(IADDR,MLNK_HDR2SAT(2)) = 1
  ELSE IF (IOBSTYPE(J) == NSATOB) THEN
    ITYPE = IOBSTYPE(J)
    ICOUNT(ITYPE) = ICOUNT(ITYPE) + 1
    INSAT = INSAT + 1
    ROBHDR(IADDR,MLNK_HDR2SAT(2)) = 1
  ELSE IF (IOBSTYPE(J) == NSCATT) THEN
    ITYPE = IOBSTYPE(J)
    ICOUNT(ITYPE) = ICOUNT(ITYPE) + 1
    INSAT = INSAT + 1
    ROBHDR(IADDR,MLNK_HDR2SAT(2)) = 1
  ELSE IF (ITYPOB(J) == NSSMI*IMULT + NSATEM) THEN
    ICOUNT(ITYPE) = ICOUNT(ITYPE) + 1
    INSAT = INSAT + 1
    ROBHDR(IADDR,MLNK_HDR2SAT(2)) = 1
  ELSE IF (ITYPOB(J) == NSTRO3*IMULT + NSATEM) THEN
    ICOUNT(ITYPE) = ICOUNT(ITYPE) + 1
    INSAT = INSAT + 1
    ROBHDR(IADDR,MLNK_HDR2SAT(2)) = 1
  ELSE IF (ITYPOB(J) == NSTOVS*IMULT + NSATEM&
      .OR. ITYPOB(J) == NSTMCD*IMULT + NSATEM) THEN
    ICOUNT(ITYPE) = ICOUNT(ITYPE) + 1
    INSAT = INSAT + 1
    ROBHDR(IADDR,MLNK_HDR2SAT(2)) = 1
  ELSE IF (IOBSTYPE(J) == NSATEM) THEN
  !-- For any other SATEM which we may have missed
  !   (due to SUOBAREA_SAT problems; 10/5/2001 by SS)
    ITYPE = IOBSTYPE(J)
    ICOUNT(ITYPE) = ICOUNT(ITYPE) + 1
    INSAT = INSAT + 1
    ROBHDR(IADDR,MLNK_HDR2SAT(2)) = 1
  ELSE
    ICOUNT(ITYPE) = ICOUNT(ITYPE) + 1
  ENDIF
ENDDO

IF (L_DEBUG) THEN
  DO J=IMINCDT,IMAXCDT
    IF (ICOUNT(J)>0) THEN
      write(0,*)'Obscode / count :',J,' / ',ICOUNT(J)
    ENDIF
  ENDDO
ENDIF

!-- Presence of variables
MINVARNO = MINVAL(NVNUMB(:))
MAXVARNO = MAXVAL(NVNUMB(:))
IF (MAXVARNO >= MINVARNO) THEN
  !-- For initialization of NVNUMBs see also obsproc:control/suvnmb.F90

  ALLOCATE(IVARNO_BIT(MINVARNO:MAXVARNO))

  !== Other bit ; initialize ==
  IBIT = bit_other
  IVARNO_BIT(:) = IBIT

  !== Surface pressure bit ==
  IBIT = bit_ps
  IVARNO_BIT(NVNUMB( 47)) = IBIT !  SURFACE PRESSURE
                                    
  !== Wind bit ==                   
  IBIT = bit_wind                   
  IVARNO_BIT(NVNUMB(  1)) = IBIT !  UPPER AIR U COMPONENT
  IVARNO_BIT(NVNUMB(  2)) = IBIT !  UPPER AIR V COMPONENT
  IVARNO_BIT(NVNUMB( 61)) = IBIT !  AMBIGUOUS V COMPONENT
  IVARNO_BIT(NVNUMB( 62)) = IBIT !  AMBIGUOUS U COMPONENT
  IVARNO_BIT(NVNUMB( 56)) = IBIT !  10M U COMPONENT
  IVARNO_BIT(NVNUMB( 57)) = IBIT !  10M V COMPONENT
  IVARNO_BIT(NVNUMB( 48)) = IBIT !  WIND DIRECTION
  IVARNO_BIT(NVNUMB( 49)) = IBIT !  WIND FORCE
  IVARNO_BIT(NVNUMB( 64)) = IBIT !  AMBIGUOUS WIND DIRECTION
  IVARNO_BIT(NVNUMB( 65)) = IBIT !  AMBIGUOUS WIND SPEED
                                    
  !== Temperature bit ==            
  IBIT = bit_t                      
  IVARNO_BIT(NVNUMB(  8)) = IBIT !  UPPER AIR TEMPERATURE
  IVARNO_BIT(NVNUMB(  9)) = IBIT !  UPPER AIR DEW POINT
  IVARNO_BIT(NVNUMB( 10)) = IBIT !  2M TEMPERATURE
  IVARNO_BIT(NVNUMB( 11)) = IBIT !  2M DEW POINT
  IVARNO_BIT(NVNUMB( 12)) = IBIT !  SURFACE TEMPERATURE
                                    
  !== Geopotential bit ==           
  IBIT = bit_z                      
  IVARNO_BIT(NVNUMB(  3)) = IBIT !  GEOPOTENTIAL
                                    
  !== Relative humidity bit ==      
  IBIT = bit_rh                     
  IVARNO_BIT(NVNUMB(  5)) = IBIT !  UPPER AIR REL. HUMIDITY
  IVARNO_BIT(NVNUMB(  7)) = IBIT !  2M REL. HUMIDITY
                                    
  !== Specific humidity bit ==      
  IBIT = bit_q                      
  IVARNO_BIT(NVNUMB( 63)) = IBIT !  SPECIFIC HUMIDITY (Q)
                                    
  !== Snow variables bit ==         
  IBIT = bit_snow                   
  IVARNO_BIT(NVNUMB( 25)) = IBIT !  SNOW DEPTH
                                    
  !== Rain bit ==                   
  IBIT = bit_rain                   
  IVARNO_BIT(NVNUMB( 34)) = IBIT !  6HR RAIN (LIQUID PART)
  IVARNO_BIT(NVNUMB( 46)) = IBIT !  6HR SNOWFALL (SOLID PART OF RAIN)
                                    
  !== Brightness temperature bit == 
  IBIT = bit_brtemp                 
  IVARNO_BIT(NVNUMB( 50)) = IBIT !  BRIGHTNESS TEMPERATURE

  !== Raw radiance bit ==           
  IBIT = bit_rawrad                 
  IVARNO_BIT(NVNUMB( 51)) = IBIT !  RAW RADIANCE
                                    
  !== Ozone bit ==                  
  IBIT = bit_ozone                  
  IVARNO_BIT(NVNUMB( 68)) = IBIT !  OZONE
                                    
  !== Thickness bit ==              
  IBIT = bit_dz                     
  IVARNO_BIT(NVNUMB(  4)) = IBIT !  THICKNESS
                                    
  !== PWC bit ==                    
  IBIT = bit_pwc                    
  IVARNO_BIT(NVNUMB(  6)) = IBIT !  PWC
                                    
  !== Time period bit ==            
  IBIT = bit_time                   
  IVARNO_BIT(NVNUMB( 33)) = IBIT !  ORIGINAL TIME PERIOD OF RAIN OBS. (TrTr)

  !... Now set :
  IVARNO_BIT(:) = IBSET(0, IVARNO_BIT(:))
  
  !..., but also ...
  IVARNO_BIT(NVNUMB( 50)) = IBSET(IVARNO_BIT(NVNUMB( 50)), bit_t    ) !  BRIGHTNESS TEMPERATURE
  IVARNO_BIT(NVNUMB( 33)) = IBSET(IVARNO_BIT(NVNUMB( 33)), bit_obs2m) !  ORIGINAL TIME PERIOD OF RAIN OBS. (TrTr)
  IVARNO_BIT(NVNUMB( 34)) = IBSET(IVARNO_BIT(NVNUMB( 34)), bit_obs2m) !  6HR RAIN (LIQUID PART)
  IVARNO_BIT(NVNUMB( 46)) = IBSET(IVARNO_BIT(NVNUMB( 46)), bit_obs2m) !  6HR SNOWFALL (SOLID PART OF RAIN)
  IVARNO_BIT(NVNUMB(  7)) = IBSET(IVARNO_BIT(NVNUMB(  7)), bit_obs2m) !  2M REL. HUMIDITY
  IVARNO_BIT(NVNUMB( 10)) = IBSET(IVARNO_BIT(NVNUMB( 10)), bit_obs2m) !  2M TEMPERATURE
  IVARNO_BIT(NVNUMB( 11)) = IBSET(IVARNO_BIT(NVNUMB( 11)), bit_obs2m) !  2M DEW POINT
  IVARNO_BIT(NVNUMB( 10)) = IBSET(IVARNO_BIT(NVNUMB( 10)), bit_snow ) !  2M TEMPERATURE
  IVARNO_BIT(NVNUMB( 33)) = IBSET(IVARNO_BIT(NVNUMB( 33)), bit_snow ) !  ORIGINAL TIME PERIOD OF RAIN OBS. (TrTr)
  IVARNO_BIT(NVNUMB( 34)) = IBSET(IVARNO_BIT(NVNUMB( 34)), bit_snow ) !  6HR RAIN (LIQUID PART)
  IVARNO_BIT(NVNUMB( 46)) = IBSET(IVARNO_BIT(NVNUMB( 46)), bit_snow ) !  6HR SNOWFALL (SOLID PART OF RAIN)

  IADDR = 0
  DO J=1,IREP
    IOFF = IPTR(J)
    IHLEN = OBSAR(IOFF+NCMHLN)
    IBLEN = OBSAR(IOFF+NCMBLN)
    IVARNO_PRESENCE = 0
    DO JLEV=1,ILEV(J)
      IOFF = IPTR(J)+IHLEN+(JLEV-1)*IBLEN
      IVARNO = OBSAR(IOFF+NCMVNM)
      IVARNO_PRESENCE = IOR(IVARNO_PRESENCE, IVARNO_BIT(IVARNO))
    ENDDO
    IADDR = IADDR + 1
    ROBHDR(IADDR, MDB_VARNO_PRESENCE_AT_HDR) = IVARNO_PRESENCE
  ENDDO

  DEALLOCATE(IVARNO_BIT)
ENDIF

!-- Actual no. of updates
IUPD = MIN(NMXUPD,NRESUPD)

!-- Header: The rest --
ILEN = IREP
IADDR = 0
DO J=1,IREP
  IOFF = IPTR(J)
  ICMFHL = OBSAR(IOFF + NCMHFLN)
  IADDR = IADDR + 1
  ROBHDR(IADDR,MLNK_HDR2BODY(2)) = ILEV(J)
  ROBHDR(IADDR,MLNK_HDR2ERRSTAT(2)) = ILEV(J)
  ROBHDR(IADDR,MLNK_HDR2UPDATE(2,1:IUPD)) = ILEV(J)
  ROBHDR(IADDR,MLNK_HDR2UPDATE(2,IUPD+1:NMXUPD)) = ILEV(J) ! For now
  ROBHDR(IADDR,MDBONM) = OBSAR(IOFF+NCMONM) ! int:seqno@hdr
  ROBHDR(IADDR,MDBOTP) = OBSAR(IOFF+NCMOTP) ! pk5int:obstype@hdr
  ROBHDR(IADDR,MDBOCH) = OBSAR(IOFF+NCMOCH) ! OBSCHAR_t:obschar@hdr
  if (LECMWF) &
   &  ROBHDR(IADDR,MDB_SUBTYPE_AT_HDR) = OBSAR(IOFF+NCMSUBTYPE) ! pk5int:subtype@hdr
  ROBHDR(IADDR,MDBDAT) = IDATOB(J) ! YYYYMMDD:date@hdr
  ROBHDR(IADDR,MDBETM) = ITIMOB(J) ! HHMMSS:time@hdr
  ROBHDR(IADDR,MDBRFL) = OBSAR(IOFF+NCMRFL) ! REPORT_RDBFLAG_t:rdbflag@hdr
  ROBHDR(IADDR,MDBRST) = OBSAR(IOFF+NCMRST) ! STATUS_t:status@hdr
  ROBHDR(IADDR,MDBREV1) = OBSAR(IOFF+NCMREV1) ! REPORT_EVENT1_t:event1@hdr
  ROBHDR(IADDR,MDBRBLE) = OBSAR(IOFF+NCMRBLE) ! REPORT_BLACKLIST_t:blacklist@hdr
  IF (.NOT.LECMWF) THEN
    ROBHDR(IADDR,MDBBOX) = OBSAR(IOFF+NCMBOX) ! pk9int:sortbox@hdr
    ROBHDR(IADDR,MDBSTD) = OBSAR(IOFF+NCMSTD) ! pk9int:sitedep@hdr
  ENDIF
  IF (L_DEGREES) THEN
    ROBHDR(IADDR,MDBLAT) = RAD2DEG(OBSAR(IOFF+NCMLAT)) ! real8:lat@hdr
    ROBHDR(IADDR,MDBLON) = RAD2DEG(OBSAR(IOFF+NCMLON)) ! real8:lon@hdr
  ELSE
    ROBHDR(IADDR,MDBLAT) = OBSAR(IOFF+NCMLAT) ! real8:lat@hdr
    ROBHDR(IADDR,MDBLON) = OBSAR(IOFF+NCMLON) ! real8:lon@hdr
  ENDIF
  ROBHDR(IADDR,MDBTLA) = OBSAR(IOFF+NCMTLA) ! pk9real:trlat@hdr
  ROBHDR(IADDR,MDBTLO) = OBSAR(IOFF+NCMTLO) ! pk9real:trlon@hdr
  ROBHDR(IADDR,MDBALT) = OBSAR(IOFF+NCMALT) ! pk9real:stalt@hdr
  ROBHDR(IADDR,MDBMOR) = OBSAR(IOFF+NCMMOR) ! pk9real:modoro@hdr
  ROBHDR(IADDR,MDBINS) = OBSAR(IOFF+ICMFHL+1) ! INSTRM_t:instspec@hdr
  ROBHDR(IADDR,MDBREV2) = OBSAR(IOFF+ICMFHL+2) ! REPORT_EVENT2_t:event2@hdr
  if (LECMWF) then
  IF (IOBSTYPE(J) == NSYNOP) THEN
    ROBHDR(IADDR,MDBHOANS) = OBSAR(IOFF+ICMFHL+NCMHOANS) ! pk9real:anemoht@hdr
    ROBHDR(IADDR,MDBHOBAS) = OBSAR(IOFF+ICMFHL+NCMHOBAS) ! pk9real:baroht@hdr
  ELSE IF (IOBSTYPE(J) == NDRIBU) THEN
    ROBHDR(IADDR,MDBHOAND) = OBSAR(IOFF+ICMFHL+NCMHOAND) ! pk9real:anemoht@hdr
    ROBHDR(IADDR,MDBHOBAD) = OBSAR(IOFF+ICMFHL+NCMHOBAD) ! pk9real:baroht@hdr
  ELSE IF (IOBSTYPE(J) == NTEMP) THEN
    ROBHDR(IADDR,MDBHOANT) = OBSAR(IOFF+ICMFHL+NCMHOANT) ! pk9real:anemoht@hdr
    ROBHDR(IADDR,MDBHOBAT) = OBSAR(IOFF+ICMFHL+NCMHOBAT) ! pk9real:baroht@hdr
  ELSE IF (IOBSTYPE(J) == NPILOT) THEN
    ROBHDR(IADDR,MDBHOANP) = OBSAR(IOFF+ICMFHL+NCMHOANP) ! pk9real:anemoht@hdr
    ROBHDR(IADDR,MDBHOBAP) = OBSAR(IOFF+ICMFHL+NCMHOBAP) ! pk9real:baroht@hdr
  ENDIF
  endif
  IF (ITYPOB(J) == NGTHRB*IMULT + NSATEM) THEN
    ROBHDR(IADDR,MDBSSIA) = OBSAR(IOFF+ICMFHL+NCMSSIA) ! pk9int:sensor@hdr
  ENDIF
ENDDO
IF (IADDR /= ILEN) THEN
  write(0,*)'***Error in ECMA2ODB(HDR): IADDR, ILEN=',IADDR,ILEN
  CALL abortdb('ECMA2ODB', 'Inconsistent no. of rows filled for HDR', iaddr)
ENDIF
CALL PUTATDB('@HDR', -1, INFO, 2)

!-- Sat: Linkage table for specific satellites --
ILEN = INSAT
INFO(1) = ILEN
INFO(2) = KPOOLNO
CALL GETATDB('@SAT', -1, INFO, 2)
IADDR = 0
DO J=1,IREP
  IF (ITYPOB(J) == NGTHRB*IMULT + NSATEM) THEN
    IADDR = IADDR + 1
    SATHDR(IADDR,MLNK_SAT2ATOVS(2)) = 1
    SATHDR(IADDR,MDB_SATID_AT_SAT) = ISTATID(J)
  ELSE IF (ITYPOB(J) == NGTHR1*IMULT + NSATEM&
      .OR. ITYPOB(J) == NGTHR2*IMULT + NSATEM) THEN
    IADDR = IADDR + 1
    SATHDR(IADDR,MLNK_SAT2RTOVS(2)) = 1
    SATHDR(IADDR,MDB_SATID_AT_SAT) = ISTATID(J)
  ELSE IF (IOBSTYPE(J) == NSATOB) THEN
    IADDR = IADDR + 1
    SATHDR(IADDR,MLNK_SAT2SATOB(2)) = 1
    SATHDR(IADDR,MDB_SATID_AT_SAT) = ISTATID(J)
  ELSE IF (IOBSTYPE(J) == NSCATT) THEN
    IADDR = IADDR + 1
    SATHDR(IADDR,MLNK_SAT2SCATT(2)) = 1
    SATHDR(IADDR,MDB_SATID_AT_SAT) = ISTATID(J)
  ELSE IF (ITYPOB(J) == NSSMI*IMULT + NSATEM) THEN
    IADDR = IADDR + 1
    SATHDR(IADDR,MLNK_SAT2SSMI(2)) = 1
    SATHDR(IADDR,MDB_SATID_AT_SAT) = ISTATID(J)
  ELSE IF (ITYPOB(J) == NSTRO3*IMULT + NSATEM) THEN
    IADDR = IADDR + 1
    SATHDR(IADDR,MLNK_SAT2REO3(2)) = 1
    SATHDR(IADDR,MDB_SATID_AT_SAT) = ISTATID(J)
  ELSE IF (ITYPOB(J) == NSTOVS*IMULT + NSATEM&
      .OR. ITYPOB(J) == NSTMCD*IMULT + NSATEM) THEN
    IADDR = IADDR + 1
    SATHDR(IADDR,MLNK_SAT2SATEM(2)) = 1
    SATHDR(IADDR,MDB_SATID_AT_SAT) = ISTATID(J)
  ELSE IF (IOBSTYPE(J) == NSATEM) THEN
  !-- For any other SATEM which we may have missed
  !   (due to SUOBAREA_SAT problems; 10/5/2001 by SS)
    IADDR = IADDR + 1
    SATHDR(IADDR,MDB_SATID_AT_SAT) = ISTATID(J)
  ENDIF
ENDDO
IF (IADDR /= ILEN) THEN
  write(0,*)'***Error in ECMA2ODB(SAT): IADDR, ILEN=',IADDR,ILEN
  CALL abortdb('ECMA2ODB', 'Inconsistent no. of rows filled for SAT', iaddr)
ENDIF
DEALLOCATE(ISTATID)
CALL PUTATDB('@SAT', -1, INFO, 2)

!-- Body (w/o update and errstat) --
ILEN = SUM(ILEV(1:IREP))
INFO(1) = ILEN
INFO(2) = KPOOLNO
CALL GETATDB('@BODY', -1, INFO, 2)
IADDR = 0
DO J=1,IREP
  IF (ILEV(J) <= 0) CYCLE
  IOFF = IPTR(J)
  IHLEN = OBSAR(IOFF+NCMHLN)
  IBLEN = OBSAR(IOFF+NCMBLN)
  ICMFBL = OBSAR(IOFF+NCMBFL)
  ICMRBLN = OBSAR(IOFF+NCMBRL)
  DO JLEV=1,ILEV(J)
    IOFF = IPTR(J)+IHLEN+(JLEV-1)*IBLEN
    IADDR = IADDR + 1
    IVARNO               = OBSAR(IOFF+NCMVNM) ! pk5int:varno@body
    ROBODY(IADDR,MDBVNM) = IVARNO
    IF (JLEV < ILEV(J) .AND. &
        (IVARNO == NVNUMB( 1) .OR. &
         IVARNO == NVNUMB(56) .OR. &
         IVARNO == NVNUMB(62))) THEN
      ZU = OBSAR(IOFF+NCMVAR)
      ZV = OBSAR(IOFF+IBLEN+NCMVAR)
      ZFORCE = SQRT(ZU*ZU+ZV*ZV)
      ROBODY(IADDR,MDB_AUX1_AT_BODY) = ZFORCE
    ELSE IF (JLEV > 1 .AND. &
        (IVARNO == NVNUMB( 2) .OR. &
         IVARNO == NVNUMB(57) .OR. &
         IVARNO == NVNUMB(61))) THEN
      ZU = OBSAR(IOFF-IBLEN+NCMVAR)
      ZV = OBSAR(IOFF+NCMVAR)
      IF (ZU==0 .AND. ZV==0) THEN
        ZDIR = 0
      ELSE
        ZDIR = ATAN2(ZU,ZV)
      ENDIF
      ZDIR = RAD2DEG(ZDIR) + 180.
      ROBODY(IADDR,MDB_AUX1_AT_BODY) = ZDIR
    ELSE
      ROBODY(IADDR,MDB_AUX1_AT_BODY) = -abs(MDIDB)
    ENDIF
    ROBODY(IADDR,MDBVCO) = OBSAR(IOFF+NCMVCO) ! pk5int:vertco_type@body
    ROBODY(IADDR,MDBRDFL) = OBSAR(IOFF+NCMRDFL) ! DATUM_RDBFLAG_t:rdbflag@body
    ROBODY(IADDR,MDBFLG) = OBSAR(IOFF+NCMFLG) ! DATUM_FLAG_t:anflag@body
    ROBODY(IADDR,MDBDSTA) = OBSAR(IOFF+NCMDSTA) ! STATUS_t:status@body
    ROBODY(IADDR,MDBDEV1) = OBSAR(IOFF+NCMDEV1) ! DATUM_EVENT1_t:event1@body
    ROBODY(IADDR,MDBDBLE) = OBSAR(IOFF+NCMDBLE) ! DATUM_BLACKLIST_t:blacklist@body
    ROBODY(IADDR,MDBESQN) = OBSAR(IOFF+NCMESQN) ! pk5int:entryno@body
    ROBODY(IADDR,MDBPPP) = OBSAR(IOFF+NCMPPP) ! pk9real:press@body
    ROBODY(IADDR,MDBPRL) = OBSAR(IOFF+NCMPRL) ! pk9real:press_rl@body
    ROBODY(IADDR,MDBVAR) = OBSAR(IOFF+NCMVAR) ! real8:obsvalue@body
    IPOINT = IOFF+ICMFBL+ICMRBLN
    ROBODY(IADDR,MDBDEV2) = OBSAR(IPOINT+1)
    IF (IOBSTYPE(J) == NSYNOP) THEN
      ROBODY(IADDR,MDBSYPC) = OBSAR(IPOINT+NCMSYPC) ! pk9int:ppcode@body
    ENDIF
    IF (IOBSTYPE(J) == NTEMP) THEN
      ROBODY(IADDR,MDBTELID) = OBSAR(IPOINT+NCMTELID) ! LEVEL_t:level@body
    ENDIF
    IF (IOBSTYPE(J) == NPILOT) THEN
      ROBODY(IADDR,MDBPILID) = OBSAR(IPOINT+NCMPILID) ! LEVEL_t:level@body
    ENDIF
    IF (ITYPOB(J) == NGTHR1*IMULT + NSATEM .or.&
        ITYPOB(J) == NGTHR2*IMULT + NSATEM) THEN
      if (LECMWF) then
        ROBODY(IADDR,MDBTORB) = OBSAR(IPOINT+NCMTORB) ! pk9real:biascorr@body
      else
        ROBODY(IADDR,MDBTORB) = OBSAR(IPOINT+NCMTORB-3)
      endif
    ENDIF
    IF (ITYPOB(J) == NGTHRB*IMULT + NSATEM) THEN
      ROBODY(IADDR,MDBTORBA) = OBSAR(IPOINT+NCMTORBA) ! pk9real:biascorr@body
    ENDIF
    IF (ITYPOB(J) == NSSMI*IMULT + NSATEM) THEN
      ROBODY(IADDR,MDBSSRB) = OBSAR(IPOINT+NCMSSRB) ! pk9real:biascorr@body
    ENDIF
    IF (IOBSTYPE(J) == NTEMP) THEN
!-- Temporary fudging: MAKECMA has put TEMP bias into the representativeness error,
!   since biascorrection word is NOT present in CMA-body for TEMPs. There we copy it
!   into the ODB's biascorr@body word -- present now in EVERY body row of ODB
      ROBODY(IADDR,MDBTORB) = OBSAR(IOFF+NCMRER) ! pk9real:biascorr@body
    ENDIF
!-- These used to belong to @update table
    IF (.not.LECMWF) THEN
      ROBODY(IADDR,MDBOMN) = OBSAR(IOFF+NCMOMN) ! pk9real:an_depar@body
      ROBODY(IADDR,MDBOMF) = OBSAR(IOFF+NCMOMF) ! pk9real:fg_depar@body
      ROBODY(IADDR,MDBFGC1) = OBSAR(IOFF+NCMFGC1) ! pk9real:fg_check_1@body
      ROBODY(IADDR,MDBFGC2) = OBSAR(IOFF+NCMFGC2) ! pk9real:fg_check_2@body
      ROBODY(IADDR,MDBRBVC)  = OBSAR(IOFF+ICMFBL+NCMRBVC)  ! pk9int:mf_vertco_type@body
      ROBODY(IADDR,MDBRBPIO) = OBSAR(IOFF+ICMFBL+NCMRBPIO) ! pk9real:mf_log_p@body
      ROBODY(IADDR,MDBRBOE)  = OBSAR(IOFF+ICMFBL+NCMRBOE)  ! pk9real:mf_stddev@body
    ELSE ! LECMWF
      ROBODY(IADDR,MDBOMN) = OBSAR(IOFF+NCMOMN) ! pk9real:an_depar@body
      ROBODY(IADDR,MDBOMF) = OBSAR(IOFF+NCMOMF) ! pk9real:fg_depar@body
      ROBODY(IADDR,MDBFGC1) = OBSAR(IOFF+NCMFGC1) ! pk9real:fg_check_1@body
      ROBODY(IADDR,MDBFGC2) = OBSAR(IOFF+NCMFGC2) ! pk9real:fg_check_2@body
    ENDIF
  ENDDO
ENDDO
IF (IADDR /= ILEN) THEN
  write(0,*)'***Error in ECMA2ODB(BODY): IADDR, ILEN=',IADDR,ILEN
  CALL abortdb('ECMA2ODB', 'Inconsistent no. of rows filled for BODY', iaddr)
ENDIF
CALL PUTATDB('@BODY', -1, INFO, 2)

!-- Body (only errstat) --
ILEN = SUM(ILEV(1:IREP))
INFO(1) = ILEN
INFO(2) = KPOOLNO
CALL GETATDB('@ERRSTAT', -1, INFO, 2)
IADDR = 0
DO J=1,IREP
  IF (ILEV(J) <= 0) CYCLE
  IOFF = IPTR(J)
  IHLEN = OBSAR(IOFF+NCMHLN)
  IBLEN = OBSAR(IOFF+NCMBLN)
  ICMFBL = OBSAR(IOFF+NCMBFL)
  ICMRBLN = OBSAR(IOFF+NCMBRL)
  DO JLEV=1,ILEV(J)
    IOFF = IPTR(J)+IHLEN+(JLEV-1)*IBLEN
    IADDR = IADDR + 1
    ROBODY(IADDR,MDBFOE) = OBSAR(IOFF+NCMFOE) ! pk9real:final_obs_error@errstat
    ROBODY(IADDR,MDBOER) = OBSAR(IOFF+NCMOER) ! pk9real:obs_error@errstat
    IF (IOBSTYPE(J) /= NTEMP) THEN
      ROBODY(IADDR,MDBRER) = OBSAR(IOFF+NCMRER) ! pk9real:repres_error@errstat
    ENDIF
    ROBODY(IADDR,MDBPER) = OBSAR(IOFF+NCMPER) ! pk9real:pers_error@errstat
    ROBODY(IADDR,MDBFGE) = OBSAR(IOFF+NCMFGE) ! pk9real:fg_error@errstat
  ENDDO
ENDDO
IF (IADDR /= ILEN) THEN
  write(0,*)'***Error in ECMA2ODB(ERRSTAT): IADDR, ILEN=',IADDR,ILEN
  CALL abortdb('ECMA2ODB', 'Inconsistent no. of rows filled for ERRSTAT', iaddr)
ENDIF
CALL PUTATDB('@ERRSTAT', -1, INFO, 2)

!-- Body (update_* -tables) --
DO JUP=1,NMXUPD
  ILEN = SUM(ILEV(1:IREP))
  INFO(1) = ILEN
  INFO(2) = KPOOLNO
  CALL GETATDB('@UPDATE', JUP, INFO, 2)
  IADDR = 0
  DO J=1,IREP
    IF (ILEV(J) <= 0) CYCLE
    IOFF = IPTR(J)
    IHLEN = OBSAR(IOFF+NCMHLN)
    IBLEN = OBSAR(IOFF+NCMBLN)
    ICMFBL = OBSAR(IOFF+NCMBFL)
    DO JLEV=1,ILEV(J)
      IOFF = IPTR(J)+IHLEN+(JLEV-1)*IBLEN+ICMFBL
      if (.NOT.LECMWF) IOFF=IOFF+1
      IF (JUP <= IUPD) THEN
        ROBODY(IADDR+JLEV,MDBIOM0(JUP)) = OBSAR(IOFF+NCMIOM0(JUP)) ! pk9real:initial@update[$NMXUPD]
        ROBODY(IADDR+JLEV,MDBIFC1(JUP)) = OBSAR(IOFF+NCMIFC1(JUP)) ! pk9real:hires@update[$NMXUPD]
        ROBODY(IADDR+JLEV,MDBIFC2(JUP)) = OBSAR(IOFF+NCMIFC2(JUP)) ! pk9real:lores@update[$NMXUPD]
        ROBODY(IADDR+JLEV,MDBIOMN(JUP)) = OBSAR(IOFF+NCMIOMN(JUP)) ! pk9real:final@update[$NMXUPD]
      ELSE
        ROBODY(IADDR+JLEV,MDBIOM0(JUP)) = -abs(MDIDB) ! pk9real:initial@update[$NMXUPD]
        ROBODY(IADDR+JLEV,MDBIFC1(JUP)) = -abs(MDIDB) ! pk9real:hires@update[$NMXUPD]
        ROBODY(IADDR+JLEV,MDBIFC2(JUP)) = -abs(MDIDB) ! pk9real:lores@update[$NMXUPD]
        ROBODY(IADDR+JLEV,MDBIOMN(JUP)) = -abs(MDIDB) ! pk9real:final@update[$NMXUPD]
      ENDIF
    ENDDO
    IADDR = IADDR + ILEV(J)
  ENDDO
  IF (IADDR /= ILEN) THEN
    write(0,*)'***Error in ECMA2ODB(UPDATE): IADDR, ILEN=',IADDR,ILEN
    CALL abortdb('ECMA2ODB', 'Inconsistent no. of rows filled for UPDATE', iaddr)
  ENDIF
  CALL PUTATDB('@UPDATE', JUP, INFO, 2)
ENDDO

I = 0
DO WHILE (I < JPHDR)
  I = I + 1
  ITYPE = ICDTHDR(I)
  IOBT = MOD(ITYPE,IMULT)
  ICDT = ITYPE/IMULT
  LLSATOB = (IOBT == NSATOB)
  LLSCATT = (IOBT == NSCATT)
  ILEN = ICOUNT(ITYPE)
  IF (L_DEBUG) write(0,*) kpoolno,': (SATHDR) ITYPE, ILEN=',ITYPE, ILEN
  IF (ILEN == 0) CYCLE
  if (.not.LECMWF .and. ICDT == NSTMCD) cycle  ! pas pour satem500
  INFO(1) = ILEN
  INFO(2) = KPOOLNO
  INFO(3) = ITYPE
  CALL GETATDB('@SATHDR', -1, INFO, 3)
!-- Satellite header --
  IADDR = 0
  DO J=1,IREP
    IF (LLSATOB .AND. IOBSTYPE(J) /= NSATOB) CYCLE
    IF (LLSCATT .AND. IOBSTYPE(J) /= NSCATT) CYCLE
    IF (.NOT.LLSATOB .AND. .NOT.LLSCATT .AND. ICODETYPE(J) /= ICDT) CYCLE
    IOFF = IPTR(J)
    ICMFHL = OBSAR(IOFF + NCMHFLN)
    IOFF = IOFF + ICMFHL
!*** satob
    IF (LLSATOB) THEN
      IADDR = IADDR + 1
      SATHDR(IADDR,MDBSBCMM) = abs(MDIDB)
      if (LECMWF) then
        SATHDR(IADDR,MDBSBCMM) = OBSAR(IOFF+NCMSBCMM) ! pk9int:comp_method@satob
        SATHDR(IADDR,MDBSBIUP) = OBSAR(IOFF+NCMSBIUP) ! pk9int:instdata@satob
        SATHDR(IADDR,MDBSBDPT) = OBSAR(IOFF+NCMSBDPT) ! pk9int:dataproc@satob
        SATHDR(IADDR,MDB_TB_AT_SATOB) = OBSAR(IOFF+NCM_tb_AT_satob)! pk9real:tb@satob
        SATHDR(IADDR,MDB_T_AT_SATOB)     = -ABS(MDIDB)  ! pk9real:t@satob
        SATHDR(IADDR,MDB_ZENITH_AT_SATOB) = -ABS(MDIDB) ! pk9real:zenith@satob
        SATHDR(IADDR,MDB_SHEAR_AT_SATOB)  = -ABS(MDIDB) ! pk9real:shear@satob
        SATHDR(IADDR,MDB_T200_AT_SATOB)   = -ABS(MDIDB) ! pk9real:t200@satob
        SATHDR(IADDR,MDB_T500_AT_SATOB)   = -ABS(MDIDB) ! pk9real:t500@satob
        SATHDR(IADDR,MDB_TOP_MEAN_T_AT_SATOB) = -ABS(MDIDB) ! pk9real:top_mean_t@satob
        SATHDR(IADDR,MDB_TOP_WV_AT_SATOB) = -ABS(MDIDB) ! pk9real:top_wv@satob
        SATHDR(IADDR,MDB_DT_BY_DP_AT_SATOB)= -ABS(MDIDB) ! pk9real:dt_by_dp@satob
        SATHDR(IADDR,MDB_P_BEST_AT_SATOB) = -ABS(MDIDB) ! pk9real:p_best@satob
        SATHDR(IADDR,MDB_U_BEST_AT_SATOB)= -ABS(MDIDB)  ! pk9real:u_best@satob
        SATHDR(IADDR,MDB_V_BEST_AT_SATOB)= -ABS(MDIDB)  ! pk9real:v_best@satob
        SATHDR(IADDR,MDB_P_OLD_AT_SATOB) = -ABS(MDIDB) ! pk9real:p_old@satob
        SATHDR(IADDR,MDB_U_OLD_AT_SATOB)= -ABS(MDIDB)  ! pk9real:u_old@satob
        SATHDR(IADDR,MDB_V_OLD_AT_SATOB)= -ABS(MDIDB)  ! pk9real:v_old@satob
        DO JLEV = 1, JPMX_SATOB_WEIGHT
          SATHDR(IADDR,MDB_WEIGHT_AT_SATOB(JLEV)) = -ABS(MDIDB)  ! pk9real:weight@satob
        ENDDO

        IF (ICODETYPE(J) == NSTB87) THEN
          SATHDR(IADDR,MDBSBQI1) = OBSAR(IOFF+NCMSBQI1) ! pk9int:QI_1@satob
          SATHDR(IADDR,MDBSBQI2) = OBSAR(IOFF+NCMSBQI2) ! pk9int:QI_2@satob
          SATHDR(IADDR,MDBSBQI3) = OBSAR(IOFF+NCMSBQI3) ! pk9int:QI_3@satob
        ELSE
          SATHDR(IADDR,MDBSBQI1) = -abs(MDIDB) ! pk9int:QI_1@satob
          SATHDR(IADDR,MDBSBQI2) = -abs(MDIDB) ! pk9int:QI_2@satob
          SATHDR(IADDR,MDBSBQI3) = -abs(MDIDB) ! pk9int:QI_3@satob
        ENDIF
      endif
!*** scatt
    ELSE IF (LLSCATT) THEN
      IADDR = IADDR + 1
      SATHDR(IADDR,MLNK_SCATT2SCATT_BODY(2)) = ILEV(J)
      SATHDR(IADDR,MDBSCSAT) = OBSAR(IOFF+NCMSCSAT) ! pk9int:track@scatt
      SATHDR(IADDR,MDBSCCNO) = OBSAR(IOFF+NCMSCCNO) ! pk9int:cellno@scatt
      SATHDR(IADDR,MDBSCPFL) = OBSAR(IOFF+NCMSCPFL) ! pk9int:prodflag@scatt
!*** satem (OLD satem)
!=== These are new items to be used in the BUFR->ODB version only
!    Were added here just to be able test the shuffle functionality
    ELSE IF (ITYPE == NSTOVS*IMULT + NSATEM&
        .or. ITYPE == NSTMCD*IMULT + NSATEM) THEN
      IADDR = IADDR + 1
      SATHDR(IADDR,MDB_DATAPROC_AT_SATEM) = +abs(MDIDB)
      SATHDR(IADDR,MDB_INSTDATA_AT_SATEM) = +abs(MDIDB)
!*** rtovs
    ELSE IF (ITYPE == NGTHR1*IMULT + NSATEM&
        .or. ITYPE == NGTHR2*IMULT + NSATEM) THEN
      IADDR = IADDR + 1
      SATHDR(IADDR,MLNK_RTOVS2RTOVS_BODY(2)) = ILEV(J)
      SATHDR(IADDR,MLNK_RTOVS2RTOVS_SLEV(2)) = 1
      SATHDR(IADDR,MLNK_RTOVS2RTOVS_MLEV(2)) = NO1DVLV
      SATHDR(IADDR,MLNK_RTOVS2RTOVS_PRED(2)) = 1
      SATHDR(IADDR,MDBSOE) = OBSAR(IOFF+NCMSOE) ! pk9real:solar_elevation@rtovs
      SATHDR(IADDR,MDBCHU) = OBSAR(IOFF+NCMCHU) ! pk9int:numchan@rtovs
      SATHDR(IADDR,MDBDPT) = OBSAR(IOFF+NCMDPT) ! pk9int:dataproc@rtovs
      SATHDR(IADDR,MDBSLC) = OBSAR(IOFF+NCMSLC) ! pk9int:loc_counter@rtovs
      SATHDR(IADDR,MDBVS1) = OBSAR(IOFF+NCMVS1) ! pk9int:vertsign_1@rtovs
      SATHDR(IADDR,MDBOZO) = OBSAR(IOFF+NCMOZO) ! pk9real:ozone@rtovs
      SATHDR(IADDR,MDBVS2) = OBSAR(IOFF+NCMVS2) ! pk9int:vertsign_2@rtovs
      SATHDR(IADDR,MDBPP1) = OBSAR(IOFF+NCMPP1) ! pk9real:press_1@rtovs
      SATHDR(IADDR,MDBCLC) = OBSAR(IOFF+NCMCLC) ! pk9int:cloud_cover@rtovs
      SATHDR(IADDR,MDBVS3) = OBSAR(IOFF+NCMVS3) ! pk9int:vertsign_3@rtovs
      SATHDR(IADDR,MDBLSQ) = OBSAR(IOFF+NCMLSQ) ! pk9int:landsea@rtovs
      SATHDR(IADDR,MDBHLS) = OBSAR(IOFF+NCMHLS) ! pk9real:landsurf_height@rtovs
      SATHDR(IADDR,MDBSKT) = OBSAR(IOFF+NCMSKT) ! pk9real:skintemp@rtovs
      SATHDR(IADDR,MDBPP2) = OBSAR(IOFF+NCMPP2) ! pk9real:press_2@rtovs
      if ((.NOT.LECMWF).and.(OBSAR(IOFF+NCMVS4) /= -abs(MDIDB))) then
        SATHDR(IADDR,MDBVS4) = OBSAR(IOFF+NCMVS4)*100
      else
        SATHDR(IADDR,MDBVS4) = OBSAR(IOFF+NCMVS4) ! pk9int:vertsign_4@rtovs
      endif
      SATHDR(IADDR,MDB1DIT) = OBSAR(IOFF+NCM1DIT) ! pk9int:iterno_1dvar@rtovs
      SATHDR(IADDR,MDB1DER) = OBSAR(IOFF+NCM1DER) ! pk9int:error_1dvar@rtovs
      SATHDR(IADDR,MDB1DCU) = OBSAR(IOFF+NCM1DCU) ! pk9int:channel_1dvar_0@rtovs
      SATHDR(IADDR,MDB1DCU1) = OBSAR(IOFF+NCM1DCU1) ! pk9int:channel_1dvar_1@rtovs
      SATHDR(IADDR,MDB1DPF) = OBSAR(IOFF+NCM1DPF) ! pk9int:presat_flags@rtovs
      SATHDR(IADDR,MDB11DIN) = OBSAR(IOFF+NCM11DIN) ! pk9int:iterno_conv_1dvar@rtovs
      SATHDR(IADDR,MDB11DFI) = OBSAR(IOFF+NCM11DFI) ! pk9int:failure_1dvar@rtovs
!*** atovs
    ELSE IF (ITYPE == NGTHRB*IMULT + NSATEM) THEN
      IADDR = IADDR + 1
      SATHDR(IADDR,MLNK_ATOVS2ATOVS_PRED(2)) = 1
      SATHDR(IADDR,MDBSCLA) = OBSAR(IOFF+NCMSCLA) ! pk9int:scanline@atovs
      SATHDR(IADDR,MDBFOVA) = OBSAR(IOFF+NCMFOVA) ! pk9int:fov@atovs
      SATHDR(IADDR,MDBSTHA) = OBSAR(IOFF+NCMSTHA) ! pk9real:station_height@atovs
      SATHDR(IADDR,MDBSAZA) = OBSAR(IOFF+NCMSAZA) ! pk9real:zenith@atovs
      SATHDR(IADDR,MDBSABA) = OBSAR(IOFF+NCMSABA) ! pk9real:bearing_azimuth@atovs
      SATHDR(IADDR,MDBSOZA) = OBSAR(IOFF+NCMSOZA) ! pk9real:solar_zenith@atovs
      SATHDR(IADDR,MDBSOBA) = OBSAR(IOFF+NCMSOBA) ! pk9real:solar_azimuth@atovs
      SATHDR(IADDR,MDBVS3A) = OBSAR(IOFF+NCMVS3A) ! pk9int:vertsign_3@atovs
      SATHDR(IADDR,MDBLSQA) = OBSAR(IOFF+NCMLSQA) ! pk9int:landsea@atovs
      SATHDR(IADDR,MDBHLSA) = OBSAR(IOFF+NCMHLSA) ! pk9real:landsurf_height@atovs
      SATHDR(IADDR,MDBSKTA) = OBSAR(IOFF+NCMSKTA) ! pk9real:skintemp@atovs
      SATHDR(IADDR,MDBPP2A) = OBSAR(IOFF+NCMPP2A) ! pk9real:press_2@atovs
      SATHDR(IADDR,MDBVS4A) = OBSAR(IOFF+NCMVS4A) ! pk9int:vertsign_4@atovs
      SATHDR(IADDR,MDB1DITA) = OBSAR(IOFF+NCM1DITA) ! pk9int:iterno_1dvar@atovs
      SATHDR(IADDR,MDB1DERA) = OBSAR(IOFF+NCM1DERA) ! pk9int:error_1dvar@atovs
      SATHDR(IADDR,MDB1DCUA) = OBSAR(IOFF+NCM1DCUA) ! pk9int:channel_1dvar_0@atovs
      SATHDR(IADDR,MDB1DCU1A) = OBSAR(IOFF+NCM1DCU1A) ! pk9int:channel_1dvar_1@atovs
      SATHDR(IADDR,MDB1DPFA) = OBSAR(IOFF+NCM1DPFA) ! pk9int:presat_flags@atovs
      SATHDR(IADDR,MDB11DINA) = OBSAR(IOFF+NCM11DINA) ! pk9int:iterno_conv_1dvar@atovs
      SATHDR(IADDR,MDB11DFIA) = OBSAR(IOFF+NCM11DFIA) ! pk9int:failure_1dvar@atovs
      SATHDR(IADDR,MDB_CLDPTOP1_AT_ATOVS) = -ABS(MDIDB) ! pk9real:cldptop_1@atovs
      SATHDR(IADDR,MDB_CLDPTOP2_AT_ATOVS) = -ABS(MDIDB) ! pk9real:cldptop_2@atovs
      SATHDR(IADDR,MDB_CLDPTOP3_AT_ATOVS) = -ABS(MDIDB) ! pk9real:cldptop_3@atovs
      SATHDR(IADDR,MDB_CLDNE1_AT_ATOVS) = -ABS(MDIDB)   ! pk9real:cldne_1@atovs
      SATHDR(IADDR,MDB_CLDNE2_AT_ATOVS) = -ABS(MDIDB)   ! pk9real:cldne_2@atovs
      SATHDR(IADDR,MDB_CLDNE3_AT_ATOVS) = -ABS(MDIDB)   ! pk9real:cldne_3@atovs
!*** ssmi
    ELSE IF (ITYPE == NSSMI*IMULT + NSATEM) THEN
      IADDR = IADDR + 1
      SATHDR(IADDR,MLNK_SSMI2SSMI_BODY(2)) = ILEV(J)
      SATHDR(IADDR,MLNK_SSMI2SSMI_SLEV(2)) = 1
      SATHDR(IADDR,MLNK_SSMI2SSMI_MLEV(2)) = NO1DVLVS
      SATHDR(IADDR,MDBORNO) = OBSAR(IOFF+NCMORNO) ! pk9int:orbit@ssmi
      SATHDR(IADDR,MDBSLNO) = OBSAR(IOFF+NCMSLNO) ! pk9int:scanline@ssmi
      SATHDR(IADDR,MDBPNAS) = OBSAR(IOFF+NCMPNAS) ! pk9int:scanpos@ssmi
      SATHDR(IADDR,MDBTOS) = OBSAR(IOFF+NCMTOS) ! pk9int:typesurf@ssmi
      SATHDR(IADDR,MDBVSG) = OBSAR(IOFF+NCMVSG) ! pk9int:vertsign@ssmi
      SATHDR(IADDR,MDBZAN) = OBSAR(IOFF+NCMZAN) ! pk9real:zenith@ssmi
      SATHDR(IADDR,MDBE1LA) = OBSAR(IOFF+NCME1LA) ! pk9real:lat_1@ssmi
      SATHDR(IADDR,MDBE1LO) = OBSAR(IOFF+NCME1LO) ! pk9real:lon_1@ssmi
      SATHDR(IADDR,MDBE1TQ) = OBSAR(IOFF+NCME1TQ) ! pk9real:timequal_1@ssmi
      SATHDR(IADDR,MDBE1DA) = OBSAR(IOFF+NCME1DA) ! YYYYMMDD:date_1@ssmi
      SATHDR(IADDR,MDBE1TI) = OBSAR(IOFF+NCME1TI) ! HHMMSS:time_1@ssmi
      SATHDR(IADDR,MDBE1TS) = OBSAR(IOFF+NCME1TS) ! pk9int:surftype_1@ssmi
      SATHDR(IADDR,MDBE1VS) = OBSAR(IOFF+NCME1VS) ! pk9int:vertsign_1@ssmi
      SATHDR(IADDR,MDBE1BT1) = OBSAR(IOFF+NCME1BT1) ! pk9real:temp1_1@ssmi
      SATHDR(IADDR,MDBE1BT2) = OBSAR(IOFF+NCME1BT2) ! pk9real:temp2_1@ssmi
      SATHDR(IADDR,MDBE2LA) = OBSAR(IOFF+NCME2LA) ! pk9real:lat_2@ssmi
      SATHDR(IADDR,MDBE2LO) = OBSAR(IOFF+NCME2LO) ! pk9real:lon_2@ssmi
      SATHDR(IADDR,MDBE2TQ) = OBSAR(IOFF+NCME2TQ) ! pk9real:timequal_2@ssmi
      SATHDR(IADDR,MDBE2DA) = OBSAR(IOFF+NCME2DA) ! YYYYMMDD:date_2@ssmi
      SATHDR(IADDR,MDBE2TI) = OBSAR(IOFF+NCME2TI) ! HHMMSS:time_2@ssmi
      SATHDR(IADDR,MDBE2TS) = OBSAR(IOFF+NCME2TS) ! pk9int:surftype_2@ssmi
      SATHDR(IADDR,MDBE2VS) = OBSAR(IOFF+NCME2VS) ! pk9int:vertsign_2@ssmi
      SATHDR(IADDR,MDBE2BT1) = OBSAR(IOFF+NCME2BT1) ! pk9real:temp1_2@ssmi
      SATHDR(IADDR,MDBE2BT2) = OBSAR(IOFF+NCME2BT2) ! pk9real:temp2_2@ssmi
      SATHDR(IADDR,MDBE3LA) = OBSAR(IOFF+NCME3LA) ! pk9real:lat_3@ssmi
      SATHDR(IADDR,MDBE3LO) = OBSAR(IOFF+NCME3LO) ! pk9real:lon_3@ssmi
      SATHDR(IADDR,MDBE3TQ) = OBSAR(IOFF+NCME3TQ) ! pk9real:timequal_3@ssmi
      SATHDR(IADDR,MDBE3DA) = OBSAR(IOFF+NCME3DA) ! YYYYMMDD:date_3@ssmi
      SATHDR(IADDR,MDBE3TI) = OBSAR(IOFF+NCME3TI) ! HHMMSS:time_3@ssmi
      SATHDR(IADDR,MDBE3TS) = OBSAR(IOFF+NCME3TS) ! pk9int:surftype_3@ssmi
      SATHDR(IADDR,MDBE3VS) = OBSAR(IOFF+NCME3VS) ! pk9int:vertsign_3@ssmi
      SATHDR(IADDR,MDBE3BT1) = OBSAR(IOFF+NCME3BT1) ! pk9real:temp1_3@ssmi
      SATHDR(IADDR,MDBE3BT2) = OBSAR(IOFF+NCME3BT2) ! pk9real:temp2_3@ssmi
      SATHDR(IADDR,MDBSSMST) = OBSAR(IOFF+NCMSSMST) ! pk9int:surftype@ssmi
      SATHDR(IADDR,MDB1DSTQ) = OBSAR(IOFF+NCM1DSTQ) ! pk9int:QC_surftype@ssmi
      SATHDR(IADDR,MDB1DNIT) = OBSAR(IOFF+NCM1DNIT) ! pk9int:iterno_conv_1dvar@ssmi
      SATHDR(IADDR,MDB1DFIN) = OBSAR(IOFF+NCM1DFIN) ! pk9int:failure_1dvar@ssmi
      SATHDR(IADDR,MDBIES) = OBSAR(IOFF+NCMIES) ! pk9real:scattering_1dvar@ssmi
      SATHDR(IADDR,MDBSSISI) = OBSAR(IOFF+NCMSSISI) ! pk9real:scattering_indep@ssmi
      SATHDR(IADDR,MDB1DERR) = OBSAR(IOFF+NCM1DERR) ! pk9real:rainrate_1dvar@ssmi
      SATHDR(IADDR,MDBSSERR) = OBSAR(IOFF+NCMSSERR) ! pk9real:rainrate_indep@ssmi
      SATHDR(IADDR,MDB1DREP) = OBSAR(IOFF+NCM1DREP) ! pk9real:tpw_1dvar@ssmi
      SATHDR(IADDR,MDB1DREW) = OBSAR(IOFF+NCM1DREW) ! pk9real:wspeed_1dvar@ssmi
      SATHDR(IADDR,MDB1DREC) = OBSAR(IOFF+NCM1DREC) ! pk9real:clwpath_1dvar@ssmi
      SATHDR(IADDR,MDBIEREP) = OBSAR(IOFF+NCMIEREP) ! pk9real:tpw_indep@ssmi
      SATHDR(IADDR,MDBIEREW) = OBSAR(IOFF+NCMIEREW) ! pk9real:wspeed_indep@ssmi
      SATHDR(IADDR,MDBIEREC) = OBSAR(IOFF+NCMIEREC) ! pk9real:clwpath_indep@ssmi
!*** reo3
    ELSE IF (ITYPE == NSTRO3*IMULT + NSATEM) THEN
      IADDR = IADDR + 1
      SATHDR(IADDR,MDBRO3IT)  = OBSAR(IOFF+NCMRO3IT)  ! pk9int:instrument_type@reo3
      SATHDR(IADDR,MDBRO3PT)  = OBSAR(IOFF+NCMRO3PT)  ! pk5int:product_type@reo3
      SATHDR(IADDR,MDBRO3LA1) = OBSAR(IOFF+NCMRO3LA1) ! pk9real:lat_fovcorner_1@reo3
      SATHDR(IADDR,MDBRO3LO1) = OBSAR(IOFF+NCMRO3LO1) ! pk9real:lon_fovcorner_1@reo3
      SATHDR(IADDR,MDBRO3LA2) = OBSAR(IOFF+NCMRO3LA2) ! pk9real:lat_fovcorner_2@reo3
      SATHDR(IADDR,MDBRO3LO2) = OBSAR(IOFF+NCMRO3LO2) ! pk9real:lon_fovcorner_2@reo3
      SATHDR(IADDR,MDBRO3LA3) = OBSAR(IOFF+NCMRO3LA3) ! pk9real:lat_fovcorner_3@reo3
      SATHDR(IADDR,MDBRO3LO3) = OBSAR(IOFF+NCMRO3LO3) ! pk9real:lon_fovcorner_3@reo3
      SATHDR(IADDR,MDBRO3LA4) = OBSAR(IOFF+NCMRO3LA4) ! pk9real:lat_fovcorner_4@reo3
      SATHDR(IADDR,MDBRO3LO4) = OBSAR(IOFF+NCMRO3LO4) ! pk9real:lon_fovcorner_4@reo3
      SATHDR(IADDR,MDBRO3SOE) = OBSAR(IOFF+NCMRO3SOE) ! pk9real:solar_elevation@reo3
      SATHDR(IADDR,MDBRO3FOV) = OBSAR(IOFF+NCMRO3FOV) ! pk9int:fov@reo3
      SATHDR(IADDR,MDBRO3CLC) = OBSAR(IOFF+NCMRO3CLC) ! pk9real:cloud_cover@reo3
      SATHDR(IADDR,MDBRO3CP)  = OBSAR(IOFF+NCMRO3CP)  ! pk9real:cloud_top_press@reo3
      SATHDR(IADDR,MDBRO3QR)  = OBSAR(IOFF+NCMRO3QR)  ! pk5int:quality_retrieval@reo3
      SATHDR(IADDR,MDBRO3NL)  = OBSAR(IOFF+NCMRO3NL)  ! pk9int:number_layers@reo3
    ENDIF
  ENDDO
  IF (IADDR /= ILEN) THEN
    write(0,*) &
      '***Error in ECMA2ODB(SATHDR): I, IADDR, ILEN, ITYPE, IOBT, ICDT =',&
      I, IADDR, ILEN, ITYPE, IOBT, ICDT
    CALL abortdb('ECMA2ODB', 'Inconsistent no. of rows filled in SATHDR', iaddr)
  ENDIF
  CALL PUTATDB('@SATHDR', -1, INFO, 3)
ENDDO

!-- Satellite single level variables --
I = 0
DO WHILE (I < JPSLEV)
  I = I + 1
  ITYPE = ICDTSLEV(I)
  ILEN = ICOUNT(ITYPE)
  IF (L_DEBUG) write(0,*) kpoolno,': (SATSLEV) ITYPE, ILEN=',ITYPE, ILEN
  IF (ILEN == 0) CYCLE
  ICDT = ITYPE/IMULT
  INFO(1) = ILEN
  INFO(2) = KPOOLNO
  INFO(3) = ITYPE
  CALL GETATDB('@SATSLEV', -1, INFO, 3)
  IADDR = 0
  DO J=1,IREP
    IF (ICODETYPE(J) /= ICDT) CYCLE
    IOFF = IPTR(J)
    ICMFHL = OBSAR(IOFF + NCMHFLN)
!*** rtovs_slev
    IF (ITYPE == NGTHR1*IMULT + NSATEM&
    .or.ITYPE == NGTHR2*IMULT + NSATEM) THEN
      IOFF = IPTR(J)+ICMFHL+NCM11DS-1
      IADDR = IADDR + 1
      SATSLEV(IADDR,MDB1DBP) = OBSAR(IOFF+NCM1DBP) ! pk9real:surfpress_1@rtovs_slev
      SATSLEV(IADDR,MDB1DAP) = OBSAR(IOFF+NCM1DAP) ! pk9real:surfpress_2@rtovs_slev
      SATSLEV(IADDR,MDB1DBST) = OBSAR(IOFF+NCM1DBST) ! pk9real:skintemp_1@rtovs_slev
      SATSLEV(IADDR,MDB1DAST) = OBSAR(IOFF+NCM1DAST) ! pk9real:skintemp_2@rtovs_slev
      SATSLEV(IADDR,MDB1DB2T) = OBSAR(IOFF+NCM1DB2T) ! pk9real:t2m_1@rtovs_slev
      SATSLEV(IADDR,MDB1DA2T) = OBSAR(IOFF+NCM1DA2T) ! pk9real:t2m_2@rtovs_slev
      SATSLEV(IADDR,MDB1DB2Q) = OBSAR(IOFF+NCM1DB2Q) ! pk9real:q2m_1@rtovs_slev
      SATSLEV(IADDR,MDB1DA2Q) = OBSAR(IOFF+NCM1DA2Q) ! pk9real:q2m_2@rtovs_slev
      SATSLEV(IADDR,MDB1DBME) = OBSAR(IOFF+NCM1DBME) ! pk9real:mwave_surfemiss_1@rtovs_slev
      SATSLEV(IADDR,MDB1DAME) = OBSAR(IOFF+NCM1DAME) ! pk9real:mwave_surfemiss_2@rtovs_slev
      SATSLEV(IADDR,MDB1DBTO) = OBSAR(IOFF+NCM1DBTO) ! pk9real:totcol_ozone_1@rtovs_slev
      SATSLEV(IADDR,MDB1DATO) = OBSAR(IOFF+NCM1DATO) ! pk9real:totcol_ozone_2@rtovs_slev
      SATSLEV(IADDR,MDB1DBCP) = OBSAR(IOFF+NCM1DBCP) ! pk9real:cloud_top_press_1@rtovs_slev
      SATSLEV(IADDR,MDB1DACP) = OBSAR(IOFF+NCM1DACP) ! pk9real:cloud_top_press_2@rtovs_slev
      SATSLEV(IADDR,MDB1DBCA) = OBSAR(IOFF+NCM1DBCA) ! pk9real:cloud_amount_1@rtovs_slev
      SATSLEV(IADDR,MDB1DACA) = OBSAR(IOFF+NCM1DACA) ! pk9real:cloud_amount_2@rtovs_slev
!*** ssmi_slev
    ELSE IF (ITYPE == NSSMI*IMULT + NSATEM) THEN
      IOFF = IPTR(J)+ICMFHL+NCM11DSS-1
      IADDR = IADDR + 1
      SATSLEV(IADDR,MDB1BPS) = OBSAR(IOFF+NCM1BPS) ! pk9real:surfpress_1@ssmi_slev
      SATSLEV(IADDR,MDB1BSTS) = OBSAR(IOFF+NCM1BSTS) ! pk9real:skintemp_1@ssmi_slev
      SATSLEV(IADDR,MDB1B2TS) = OBSAR(IOFF+NCM1B2TS) ! pk9real:t2m_1@ssmi_slev
      SATSLEV(IADDR,MDB1B2QS) = OBSAR(IOFF+NCM1B2QS) ! pk9real:q2m_1@ssmi_slev
      SATSLEV(IADDR,MDB1BPWS) = OBSAR(IOFF+NCM1BPWS) ! pk9real:pwc_1@ssmi_slev
      SATSLEV(IADDR,MDB1BCLS) = OBSAR(IOFF+NCM1BCLS) ! pk9real:clw_1@ssmi_slev
      SATSLEV(IADDR,MDB1BSUS) = OBSAR(IOFF+NCM1BSUS) ! pk9real:u10m_1@ssmi_slev
      SATSLEV(IADDR,MDB1BSVS) = OBSAR(IOFF+NCM1BSVS) ! pk9real:v10m_1@ssmi_slev
      SATSLEV(IADDR,MDB1A2QS) = OBSAR(IOFF+NCM1A2QS) ! pk9real:q2m_2@ssmi_slev
      SATSLEV(IADDR,MDB1APWS) = OBSAR(IOFF+NCM1APWS) ! pk9real:pwc_2@ssmi_slev
      SATSLEV(IADDR,MDB1ACLS) = OBSAR(IOFF+NCM1ACLS) ! pk9real:clw_2@ssmi_slev
      SATSLEV(IADDR,MDB1ASWS) = OBSAR(IOFF+NCM1ASWS) ! pk9real:wspeed10m_2@ssmi_slev
      SATSLEV(IADDR,MDBSIPWS) = OBSAR(IOFF+NCMSIPWS) ! pk9real:indep_pwc@ssmi_slev
      SATSLEV(IADDR,MDBSICLS) = OBSAR(IOFF+NCMSICLS) ! pk9real:indep_clw@ssmi_slev
      SATSLEV(IADDR,MDBSISWS) = OBSAR(IOFF+NCMSISWS) ! pk9real:indep_wspeed10m@ssmi_slev
    ENDIF
  ENDDO
  IF (IADDR /= ILEN) THEN
    write(0,*)'***Error in ECMA2ODB(SATSLEV): IADDR, ILEN, ITYPE=',IADDR,ILEN,ITYPE
    CALL abortdb('ECMA2ODB', 'Inconsistent no. of rows filled in SATSLEV', iaddr)
  ENDIF
  CALL PUTATDB('@SATSLEV', -1, INFO, 3)
ENDDO

!-- Satellite bias correction predictors --
I = 0
DO WHILE (I < JPRED)
  I = I + 1
  ITYPE = ICDTPRED(I)
  ILEN = ICOUNT(ITYPE)
  IF (L_DEBUG) write(0,*) kpoolno,': (SATPRED) ITYPE, ILEN=',ITYPE, ILEN
  IF (ILEN == 0) CYCLE
  ICDT = ITYPE/IMULT
  INFO(1) = ILEN
  INFO(2) = KPOOLNO
  INFO(3) = ITYPE
  CALL GETATDB('@SATPRED', -1, INFO, 3)
  IADDR = 0
  DO J=1,IREP
    IF (ICODETYPE(J) /= ICDT) CYCLE
    IOFF = IPTR(J)
    ICMFHL = OBSAR(IOFF + NCMHFLN)
    IOFF = IOFF + ICMFHL
!*** rtovs_pred
    IF (ITYPE == NGTHR1*IMULT + NSATEM&
    .or.ITYPE == NGTHR2*IMULT + NSATEM) THEN
      IADDR = IADDR + 1
      SATPRED(IADDR,MDB1BCP1) = OBSAR(IOFF+NCM1BCP1) ! pk9real:predictor_1@rtovs_pred
      SATPRED(IADDR,MDB1BCP2) = OBSAR(IOFF+NCM1BCP2) ! pk9real:predictor_2@rtovs_pred
      SATPRED(IADDR,MDB1BCP3) = OBSAR(IOFF+NCM1BCP3) ! pk9real:predictor_3@rtovs_pred
      SATPRED(IADDR,MDB1BCP4) = OBSAR(IOFF+NCM1BCP4) ! pk9real:predictor_4@rtovs_pred
      SATPRED(IADDR,MDB1BCP5) = OBSAR(IOFF+NCM1BCP5) ! pk9real:predictor_5@rtovs_pred
      SATPRED(IADDR,MDB1BCP6) = OBSAR(IOFF+NCM1BCP6) ! pk9real:predictor_6@rtovs_pred
      SATPRED(IADDR,MDB1BCP7) = OBSAR(IOFF+NCM1BCP7) ! pk9real:predictor_7@rtovs_pred
      SATPRED(IADDR,MDB1BCP8) = OBSAR(IOFF+NCM1BCP8) ! pk9real:predictor_8@rtovs_pred
      SATPRED(IADDR,MDB1BCP9) = OBSAR(IOFF+NCM1BCP9) ! pk9real:predictor_9@rtovs_pred
      SATPRED(IADDR,MDB1BCP10) = OBSAR(IOFF+NCM1BCP10) ! pk9real:predictor_10@rtovs_pred
      SATPRED(IADDR,MDB1BCP11) = OBSAR(IOFF+NCM1BCP11) ! pk9real:predictor_11@rtovs_pred
      SATPRED(IADDR,MDB1BCP12) = OBSAR(IOFF+NCM1BCP12) ! pk9real:predictor_12@rtovs_pred
      SATPRED(IADDR,MDB1BCP13) = OBSAR(IOFF+NCM1BCP13) ! pk9real:predictor_13@rtovs_pred
      SATPRED(IADDR,MDB1BCP14) = OBSAR(IOFF+NCM1BCP14) ! pk9real:predictor_14@rtovs_pred
      SATPRED(IADDR,MDB1BCP15) = OBSAR(IOFF+NCM1BCP15) ! pk9real:predictor_15@rtovs_pred
      SATPRED(IADDR,MDB1BCP16) = OBSAR(IOFF+NCM1BCP16) ! pk9real:predictor_16@rtovs_pred
!*** atovs_pred
    ELSE IF (ITYPE == NGTHRB*IMULT + NSATEM) THEN
      IADDR = IADDR + 1
      SATPRED(IADDR,MDB1BCP1A) = OBSAR(IOFF+NCM1BCP1A) ! pk9real:predictor_1@atovs_pred
      SATPRED(IADDR,MDB1BCP2A) = OBSAR(IOFF+NCM1BCP2A) ! pk9real:predictor_2@atovs_pred
      SATPRED(IADDR,MDB1BCP3A) = OBSAR(IOFF+NCM1BCP3A) ! pk9real:predictor_3@atovs_pred
      SATPRED(IADDR,MDB1BCP4A) = OBSAR(IOFF+NCM1BCP4A) ! pk9real:predictor_4@atovs_pred
      SATPRED(IADDR,MDB1BCP5A) = OBSAR(IOFF+NCM1BCP5A) ! pk9real:predictor_5@atovs_pred
      SATPRED(IADDR,MDB1BCP6A) = OBSAR(IOFF+NCM1BCP6A) ! pk9real:predictor_6@atovs_pred
      SATPRED(IADDR,MDB1BCP7A) = OBSAR(IOFF+NCM1BCP7A) ! pk9real:predictor_7@atovs_pred
      SATPRED(IADDR,MDB1BCP8A) = OBSAR(IOFF+NCM1BCP8A) ! pk9real:predictor_8@atovs_pred
      SATPRED(IADDR,MDB1BCP9A) = OBSAR(IOFF+NCM1BCP9A) ! pk9real:predictor_9@atovs_pred
      SATPRED(IADDR,MDB1BCP10A) = OBSAR(IOFF+NCM1BCP10A) ! pk9real:predictor_10@atovs_pred
      SATPRED(IADDR,MDB1BCP11A) = OBSAR(IOFF+NCM1BCP11A) ! pk9real:predictor_11@atovs_pred
      SATPRED(IADDR,MDB1BCP12A) = OBSAR(IOFF+NCM1BCP12A) ! pk9real:predictor_12@atovs_pred
      SATPRED(IADDR,MDB1BCP13A) = OBSAR(IOFF+NCM1BCP13A) ! pk9real:predictor_13@atovs_pred
      SATPRED(IADDR,MDB1BCP14A) = OBSAR(IOFF+NCM1BCP14A) ! pk9real:predictor_14@atovs_pred
      SATPRED(IADDR,MDB1BCP15A) = OBSAR(IOFF+NCM1BCP15A) ! pk9real:predictor_15@atovs_pred
      SATPRED(IADDR,MDB1BCP16A) = OBSAR(IOFF+NCM1BCP16A) ! pk9real:predictor_16@atovs_pred
    ENDIF
  ENDDO
  IF (IADDR /= ILEN) THEN
    write(0,*)'***Error in ECMA2ODB(SATPRED): IADDR, ILEN, ITYPE=',IADDR,ILEN,ITYPE
    CALL abortdb('ECMA2ODB', 'Inconsistent no. of rows filled in SATPRED', iaddr)
  ENDIF
!*** atovs_pred
  IF (ILEN > 0 .AND. (ITYPE == NGTHRB*IMULT + NSATEM)) THEN
    DO JUP=1,NMXUPD
      IADDR = 0
!OCL NOVREC
      DO J=1,IREP
        IF (ICODETYPE(J) /= ICDT) CYCLE
        IOFF = IPTR(J)
        ICMFHL = OBSAR(IOFF + NCMHFLN)
        IOFF = IOFF + ICMFHL
        IADDR = IADDR + 1
        IF (JUP <= IUPD) THEN
          SATPRED(IADDR,MDB1BCPTS1(JUP)) = OBSAR(IOFF+NCM1BCPTS1(JUP)) ! pk9real:skintemp[$NMXUPD]@atovs_pred
        ELSE
          SATPRED(IADDR,MDB1BCPTS1(JUP)) = -abs(MDIDB) ! pk9real:skintemp[$NMXUPD]@atovs_pred
        ENDIF
      ENDDO
    ENDDO
  ENDIF
  CALL PUTATDB('@SATPRED', -1, INFO, 3)
ENDDO

!-- Satellite multilevel variables --
I = 0
DO WHILE (I < JPMLEV)
  I = I + 1
  ITYPE = ICDTMLEV(I)
  ILEN = ICOUNT(ITYPE)
  IF (L_DEBUG) write(0,*) kpoolno,': (SATMLEV) ITYPE, ILEN=',ITYPE, ILEN
  IF (ILEN == 0) CYCLE
  ICDT = ITYPE/IMULT
  ILEN = ILEN * ICNTLEN(I)
  INFO(1) = ILEN
  INFO(2) = KPOOLNO
  INFO(3) = ITYPE
  CALL GETATDB('@SATMLEV', -1, INFO, 3)
  IADDR = 0
  DO J=1,IREP
    IF (ICODETYPE(J) /= ICDT) CYCLE
    IOFF = IPTR(J)
    ICMFHL = OBSAR(IOFF + NCMHFLN)
!*** rtovs_mlev
    IF (ITYPE == NGTHR1*IMULT + NSATEM&
    .or.ITYPE == NGTHR2*IMULT + NSATEM) THEN
      DO JLEV=1,ICNTLEN(I)
        IOFF = IPTR(J)+ICMFHL+(JLEV-1)*NO1DVVA+NCM11DL-1
        IADDR = IADDR + 1
        SATMLEV(IADDR,MDB1DVP) = OBSAR(IOFF+NCM1DVP) ! pk9real:press@rtovs_mlev
        SATMLEV(IADDR,MDB1DVT1) = OBSAR(IOFF+NCM1DVT1) ! pk9real:temp_1@rtovs_mlev
        SATMLEV(IADDR,MDB1DVT2) = OBSAR(IOFF+NCM1DVT2) ! pk9real:temp_2@rtovs_mlev
        SATMLEV(IADDR,MDB1DVQ1) = OBSAR(IOFF+NCM1DVQ1) ! pk9real:q_1@rtovs_mlev
        SATMLEV(IADDR,MDB1DVQ2) = OBSAR(IOFF+NCM1DVQ2) ! pk9real:q_2@rtovs_mlev
        SATMLEV(IADDR,MDB1DVO1) = OBSAR(IOFF+NCM1DVO1) ! pk9real:ozone_1@rtovs_mlev
        SATMLEV(IADDR,MDB1DVO2) = OBSAR(IOFF+NCM1DVO2) ! pk9real:ozone_2@rtovs_mlev
      ENDDO
!*** ssmi_mlev
    ELSE IF (ITYPE == NSSMI*IMULT + NSATEM) THEN
      DO JLEV=1,ICNTLEN(I)
        IOFF = IPTR(J)+ICMFHL+(JLEV-1)*NO1DVVAS+NCM11DLS-1
        IADDR = IADDR + 1
        SATMLEV(IADDR,MDB1DVPS) = OBSAR(IOFF+NCM1DVPS) ! pk9real:press@ssmi_mlev
        SATMLEV(IADDR,MDB1DVBT) = OBSAR(IOFF+NCM1DVBT) ! pk9real:temp_1@ssmi_mlev
        SATMLEV(IADDR,MDB1DVAT) = OBSAR(IOFF+NCM1DVAT) ! pk9real:temp_2@ssmi_mlev
        SATMLEV(IADDR,MDB1DVBQ) = OBSAR(IOFF+NCM1DVBQ) ! pk9real:q_1@ssmi_mlev
        SATMLEV(IADDR,MDB1DVAQ) = OBSAR(IOFF+NCM1DVAQ) ! pk9real:q_2@ssmi_mlev
        SATMLEV(IADDR,MDB1DVBC) = OBSAR(IOFF+NCM1DVBC) ! pk9real:clw_1@ssmi_mlev
        SATMLEV(IADDR,MDB1DVAC) = OBSAR(IOFF+NCM1DVAC) ! pk9real:clw_2@ssmi_mlev
      ENDDO
    ENDIF
  ENDDO
  IF (IADDR /= ILEN) THEN
    write(0,*)'***Error in ECMA2ODB(SATMLEV): IADDR, ILEN, ITYPE=',IADDR,ILEN,ITYPE
    CALL abortdb('ECMA2ODB', 'Inconsistent no. of rows filled in SATMLEV', iaddr)
  ENDIF
  CALL PUTATDB('@SATMLEV', -1, INFO, 3)
ENDDO

!-- Satellite body --
I = 0
DO WHILE (I < JPBODY)
  I = I + 1
  ITYPE = ICDTBODY(I)
  ILEN = ICOUNT(ITYPE)
  IF (L_DEBUG) write(0,*) kpoolno,': (SATBODY-1) ITYPE, ILEN=',ITYPE, ILEN
  IF (ILEN == 0) CYCLE
  ICDT = ITYPE/IMULT
  IOBT = MOD(ITYPE,IMULT)
  LLSCATT = (IOBT == NSCATT)
  ILEN=0
  IF (LLSCATT) THEN
    DO J=1,IREP
      IF (IOBSTYPE(J) == ITYPE) ILEN = ILEN+ILEV(J)
    ENDDO
  ELSE
    DO J=1,IREP
      IF (ITYPOB(J) == ITYPE) ILEN = ILEN+ILEV(J)
    ENDDO
  ENDIF
  IF (L_DEBUG) write(0,*) kpoolno,': (SATBODY-2) ITYPE, ILEN=',ITYPE, ILEN
  IF (ILEN == 0) CYCLE
  INFO(1) = ILEN
  INFO(2) = KPOOLNO
  INFO(3) = ITYPE
  CALL GETATDB('@SATBODY', -1, INFO, 3)
  IADDR = 0
  DO J=1,IREP
    IF (ILEV(J) <= 0) CYCLE
    IF (.NOT. LLSCATT .AND. ICODETYPE(J) /= ICDT  ) CYCLE
    IF (      LLSCATT .AND. IOBSTYPE(J)  /= NSCATT) CYCLE
    IOFF = IPTR(J)
    IHLEN = OBSAR(IOFF+NCMHLN)
    IBLEN = OBSAR(IOFF+NCMBLN)
    ICMFBL = OBSAR(IOFF+NCMBFL)
    ICMRBLN = OBSAR(IOFF+NCMBRL)
!*** scatt_body
    IF (LLSCATT) THEN
      DO JLEV=1,ILEV(J)
        IOFF = IPTR(J)+IHLEN+(JLEV-1)*IBLEN+ICMFBL+ICMRBLN
        IADDR = IADDR + 1
        SATBODY(IADDR,MDBSCBAA) = OBSAR(IOFF+NCMSCBAA) ! pk9real:azimuth@scatt_body
        SATBODY(IADDR,MDBSCBIA) = OBSAR(IOFF+NCMSCBIA) ! pk9real:incidence@scatt_body
        SATBODY(IADDR,MDBSCKP) = OBSAR(IOFF+NCMSCKP) ! pk9real:Kp@scatt_body
        SATBODY(IADDR,MDBSCIRF) = OBSAR(IOFF+NCMSCIRF) ! pk9real:invresid_1@scatt_body
        SATBODY(IADDR,MDBSCIRS) = OBSAR(IOFF+NCMSCIRS) ! pk9real:invresid_2@scatt_body
        SATBODY(IADDR,MDBSCDIS) = OBSAR(IOFF+NCMSCDIS) ! pk9real:dirskill@scatt_body
      ENDDO
!*** rtovs_body
    ELSE IF (ITYPE == NGTHR1*IMULT + NSATEM&
         .or.ITYPE == NGTHR2*IMULT + NSATEM) THEN
      DO JLEV=1,ILEV(J)
        if (LECMWF) then
          IOFF = IPTR(J)+IHLEN+(JLEV-1)*IBLEN+ICMFBL+ICMRBLN
        else
          IOFF = IPTR(J)+IHLEN+(JLEV-1)*IBLEN+ICMFBL+ICMRBLN-3  ! pb canari
        endif
        IADDR = IADDR + 1
        SATBODY(IADDR,MDB1DVC) = OBSAR(IOFF+NCM1DVC) ! pk9real:radcost@rtovs_body
        SATBODY(IADDR,MDBTORDE) = OBSAR(IOFF+NCMTORDE) ! pk9real:depar@rtovs_body
      ENDDO
!*** ssmi_body
    ELSE IF (ITYPE == NSSMI*IMULT + NSATEM) THEN
      DO JLEV=1,ILEV(J)
        IOFF = IPTR(J)+IHLEN+(JLEV-1)*IBLEN+ICMFBL+ICMRBLN
        IADDR = IADDR + 1
        SATBODY(IADDR,MDBS1DVC) = OBSAR(IOFF+NCMS1DVC) ! pk9real:radcost@ssmi_body
        SATBODY(IADDR,MDBSSRDE) = OBSAR(IOFF+NCMSSRDE) ! pk9real:depar@ssmi_body
        SATBODY(IADDR,MDBSSCCF) = OBSAR(IOFF+NCMSSCCF) ! pk9real:frequency@ssmi_body
        SATBODY(IADDR,MDBSSCBW) = OBSAR(IOFF+NCMSSCBW) ! pk9real:bandwidth@ssmi_body
        SATBODY(IADDR,MDBSSANP) = OBSAR(IOFF+NCMSSANP) ! pk9real:polarisation@ssmi_body
      ENDDO
    ENDIF
  ENDDO
  IF (IADDR /= ILEN) THEN
    write(0,*)'***Error in ECMA2ODB(SATBODY): IADDR, ILEN, ITYPE=',IADDR,ILEN,ITYPE
    CALL abortdb('ECMA2ODB', 'Inconsistent no. of rows filled in SATBODY', iaddr)
  ENDIF
  CALL PUTATDB('@SATBODY', -1, INFO, 3)
ENDDO

!IF (L_DEBUG) THEN
!  CALL DUMPCMA('scatt', 0, NSCATT, (/246,247,248,1263,1264,1268,1269,1270/))
!ENDIF

!-- Deallocate --
DEALLOCATE(IPTR)
DEALLOCATE(ILEV)
DEALLOCATE(IOBSTYPE)
DEALLOCATE(ICODETYPE)
DEALLOCATE(IDATOB)
DEALLOCATE(ITIMOB)
DEALLOCATE(ITYPOB)
DEALLOCATE(ICOUNT)

END SUBROUTINE ECMA2ODB
