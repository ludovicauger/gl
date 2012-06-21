SUBROUTINE WROUTGPGB(PGGFLD,KGPTOT,KGPTOTG,KGPTOTMX,KGGMAX,KGRIBIO,&
 & CDLEVTYPE,CDMODE)  

!**** *WROUTGPGB* - GRIB codes and writes out grid-point fields

!     Purpose.
!     --------
!     Write out gridpoint fields in GRIB

!**   Interface.
!     ----------
!        *CALL* *WROUTGPGB*(...)

!        Explicit arguments : PGGFLD  - fields to be written out   
!        -------------------- KGPTOT  - number of gridpoints on your proc.
!                             KGPTOTG - global number of gridpoints 
!                             KGGMAX  - number of fields to write out
!                             KGRIBIO - help array for GRIB coding
!                             CDLEVTYPE - type of level for fields
!                             CDMODE - mode to open files 

!        Implicit arguments :      
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.    - PRGRIBENC - modify GRIB headers, output resolution
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!       Original : 01-12-14 Adapted from WR****
!       J.Hague(IBM)/M.Hamrud 15-03-02  - Improvements in message passing
!       P.Towers 13-11-02 - Fixes for fewer writers than gatherers
!       John Hague : 13-01-03 WAIT if NPROC=1
!       P.Towers 23-04-03 - Added ISETFIELDCOUNTFDB logic
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCT0   , ONLY : LFPOS   ,NPROC   ,&
 & NPRGPNS  ,NPRGPEW  
USE YOMFPCT0 , ONLY : NFPCT0
USE YOMFPC   , ONLY : CFPFMT
USE YOMCT3   , ONLY : NSTEP
USE YOMMSC   , ONLY : NINTLEN
USE YOMMP    , ONLY : MYPROC  ,&
 & NOUTTYPE ,NPRCIDS ,LSPLITOUT,NGATHOUT,NWRTOUT,NBLKOUT,&
 & NSTA     ,NONL    ,NPTRFRSTLAT, NFRSTLAT ,NLSTLAT,&
 & NUMPROCFP  
USE YOMLUN   , ONLY :    NULERR
USE YOMGRB   , ONLY : NSEC0    ,NSEC1    ,NSEC2GG ,NSEC3    ,&
 & NSEC4    ,RSEC3   ,RSEC2,MSEC2GG  ,SSEC3   ,SSEC2    ,NSTEPLPP  
USE YOMGEM   , ONLY : NLOENG   ,NGPTOTL
USE YOMOP    , ONLY :     CFNGG    ,LINC     ,NFDBREF  
USE YOMDYN   , ONLY : TSTEP
USE YOMTAG   , ONLY : MTAGDISTGP
USE MPL_MODULE
USE YOMGSTATS, ONLY : LSYNCSTATS

IMPLICIT NONE

!DUMMY VARIABLES

INTEGER(KIND=JPIM),INTENT(IN)    :: KGPTOT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGGMAX 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGGFLD(KGPTOT,KGGMAX) 
INTEGER(KIND=JPIM)               :: KGPTOTG ! Argument NOT used
INTEGER(KIND=JPIM)               :: KGPTOTMX ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KGRIBIO(2,KGGMAX) 
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDLEVTYPE 
CHARACTER(LEN=1)                 :: CDMODE ! UNDETERMINED INTENT
!     EXTERNAL INTEGER FUNCTIONS
INTEGER(KIND=JPIM), EXTERNAL :: ISETVALFDB
INTEGER(KIND=JPIM), EXTERNAL :: IWRITEFDB
INTEGER(KIND=JPIM), EXTERNAL :: ISETFIELDCOUNTFDB

!LOCAL VARIABLES

REAL(KIND=JPRB)    :: ZFPDAT(KGPTOTG)
REAL(KIND=JPRB)    :: ZRCV(KGPTOTMX*NBLKOUT,NPRGPNS,NPRGPEW)
INTEGER(KIND=JPIM) :: ISEC0(SIZE(NSEC0)),ISEC1(SIZE(NSEC1))
INTEGER(KIND=JPIM) :: ISEC2(MAX(SIZE(NSEC2GG),SIZE(MSEC2GG)))
INTEGER(KIND=JPIM) :: ISEC3(SIZE(NSEC3)),ISEC4(SIZE(NSEC4))
INTEGER(KIND=JPIM) :: IGRIB(KGPTOTG)
INTEGER(KIND=JPIM) :: ISREQ(KGGMAX)
INTEGER(KIND=JPIM) :: ILENF,IWORD,IERR,ILEVEL,IGRIBCD,IINC,ISTAT,IFLDOUT
INTEGER(KIND=JPIM) :: IRCV,ITAG,ISND,IFNLEN,IUGG,ITAG2,IBLK
INTEGER(KIND=JPIM) :: IWPROC(KGGMAX),IGPROC(KGGMAX)
INTEGER(KIND=JPIM) :: IJH,IJL,IJF
INTEGER(KIND=JPIM) :: JFLOOP,JF,JA,JB
INTEGER(KIND=JPIM) :: IBUF(3)
INTEGER(KIND=JPIM) :: IMYCOUNT
CHARACTER :: CLEVT*3
CHARACTER :: CLR1*5,CLR2*4,CLPAR*3,CLEVEL*4
CHARACTER :: CLR3*5,CLR4*5
CHARACTER :: CLFNGG*30
CHARACTER :: CLFLNAM*30
CHARACTER :: CLFNUA*30
CHARACTER (LEN = 4) ::  CLGGXTRA
CHARACTER (LEN = 9) ::  CLGGUXTRA

LOGICAL :: LLOPENF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
#include "pregrbenc.h"
END INTERFACE

#include "abor1.intfb.h"
#include "ppbuffer.intfb.h"
#include "ppopen.intfb.h"
#include "set2pe.intfb.h"

!     ------------------------------------------------------------------

!  PREPARATIONS

IF (LHOOK) CALL DR_HOOK('WROUTGPGB',0,ZHOOK_HANDLE)
LLOPENF = .FALSE.

IF(CDLEVTYPE == 'm') THEN
  CLEVT='ML'
ELSEIF(CDLEVTYPE == 'p') THEN
  CLEVT='PL'
ELSEIF(CDLEVTYPE == 'v') THEN
  CLEVT='PV'
ELSEIF(CDLEVTYPE == 't') THEN
  CLEVT='TH'
ELSEIF(CDLEVTYPE == 's') THEN
  CLEVT='SFC'
ELSE
  CALL ABOR1('WROUTGPGB:UNKNOWN LEVEL TYPE')
ENDIF

ILENF=SIZE(ZFPDAT)

! CREATE FILENAMES AND/OR PREPARE FOR WRITING

IF(NOUTTYPE == 2) THEN ! Writing to FDB

  CALL GSTATS(1884,0)
  ISTAT = ISETVALFDB(NFDBREF,'repr','gg')
  ISTAT = ISETVALFDB(NFDBREF,'levt',cdlevtype)
  CALL GSTATS(1884,1)

ELSE                   ! Not writing to FDB

  CLFNGG = ' '
  CLR1 = CFNGG(1:5)
  CLR2 = CFNGG(6:9)
  CLR3 = 'ICMFP'
  CLR4 = 'ICMUA'
  IF (LINC) THEN
    IINC = NINT(REAL(NSTEP,JPRB)*TSTEP/3600._JPRB)
  ELSE
    IINC = NSTEP
  ENDIF

  IF (NSTEP < 0) THEN
    IF (LFPOS) THEN
      IF( NFPCT0 < 0 ) THEN
        WRITE(CLFNGG,'(A5,A4,I5.4)') CLR3,CLR2,NSTEP
      ELSE
        WRITE(CLFNGG,'(A5,A4,I5.4)') CLR1,CLR2,NSTEP
        WRITE(CLFNUA,'(A5,A4,I5.4)') CLR4,CLR2,NSTEP
      ENDIF
    ELSE
      WRITE(CLFNGG,'(A5,A4,I5.4)') CLR1,CLR2,NSTEP
    ENDIF
  ELSE
    IF (LFPOS) THEN
      IF( NFPCT0 < 0 ) THEN
        WRITE(CLFNGG,'(A5,A4,''+'',I6.6)') CLR3,CLR2,IINC
      ELSE
        WRITE(CLFNGG,'(A5,A4,''+'',I6.6)') CLR1,CLR2,IINC
        WRITE(CLFNUA,'(A5,A4,''+'',I6.6)') CLR4,CLR2,IINC
      ENDIF
    ELSE
      WRITE(CLFNGG,'(A5,A4,''+'',I6.6)') CLR1,CLR2,IINC
    ENDIF
  ENDIF

  IF( .NOT.LSPLITOUT .AND. MYPROC == 1 )THEN
    IF (LFPOS.AND.NFPCT0 < 0) THEN
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1730,0)
      CALL PBOPEN(IUGG,CLFNGG,CDMODE,IERR)
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1730,1)
      IF( IERR /= 0 )THEN
        WRITE(NULERR,'(2A,I6)')&
         & ' WROUTGPGB: GG ERROR ON PBOPEN.1 CALL ',CLFNGG,IERR  
        CALL ABOR1(' WROUTGPGB: GG ERROR ON PBOPEN.1 CALL')
      ENDIF
      LLOPENF = .TRUE.
    ELSEIF(LFPOS) THEN
      IF( NFPCT0 /= 0 ) THEN
        CALL PPOPEN(CLFNGG)
      ELSE
        IF(CLEVT == 'SFC') THEN
          IF (.NOT.LSYNCSTATS) CALL GSTATS(1730,0)
          CALL PBOPEN(IUGG,CLFNGG,CDMODE,IERR)
          IF (.NOT.LSYNCSTATS) CALL GSTATS(1730,1)
        ELSE
          IF (.NOT.LSYNCSTATS) CALL GSTATS(1730,0)
          CALL PBOPEN(IUGG,CLFNUA,CDMODE,IERR)
          IF (.NOT.LSYNCSTATS) CALL GSTATS(1730,1)
        ENDIF
        IF( IERR /= 0 )THEN
          WRITE(NULERR,'(2A,I6)')&
           & ' WROUTGPGB: UA ERROR ON PBOPEN CALL ',CLFNUA,IERR  
          CALL ABOR1(' WROUTGPGB: UA ERROR ON PBOPEN CALL')
        ENDIF
        LLOPENF = .TRUE.
      ENDIF
    ELSE
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1884,0)
      CALL PPOPEN(CLFNGG)
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1884,1)
    ENDIF
  ENDIF
ENDIF

! Define which processors are gathering fields and which ones are writing
IMYCOUNT=0
IFLDOUT=(((NPROC-1)/NGATHOUT)+1)*NBLKOUT
DO JFLOOP=1,KGGMAX,IFLDOUT
  DO JF=JFLOOP,MIN(KGGMAX,JFLOOP+IFLDOUT-1)
! Task that gathers this JF
    IGPROC(JF)=((JF-JFLOOP)/NBLKOUT)*NGATHOUT+1 
! Task that writes this JF
    IWPROC(JF)=((((JF-JFLOOP)/NBLKOUT)*NGATHOUT)/NWRTOUT)*NWRTOUT+1
    IF(IWPROC(JF) == MYPROC) IMYCOUNT=IMYCOUNT+1
  ENDDO
ENDDO 

IF(NOUTTYPE == 2) THEN
  ISTAT = ISETFIELDCOUNTFDB(NFDBREF,KGGMAX,IMYCOUNT)
  IF(ISTAT /= 0) THEN
    WRITE(NULERR,'(A,I4)') ' ISETFIELDCOUNTFDB RETURNS ',ISTAT
    CALL ABOR1('WROUTGPGB: ISETFIELDCOUNTFDB')
  ENDIF
ENDIF

! GATHER/GRIB CODE AND WRITE OUT FIELDS
DO JFLOOP=1,KGGMAX,IFLDOUT ! Main loop over fields

! Send my part of each of the grid point fields to the respective
! output processor

  IJF=0
  IF (.NOT.LSYNCSTATS) CALL GSTATS(688,0)
  DO JF=JFLOOP,MIN(KGGMAX,JFLOOP+IFLDOUT-1),NBLKOUT
    IJF=IJF+1
    IJL=JF
    IJH=MIN(IJL+NBLKOUT-1,KGGMAX)
    CALL MPL_SEND(PGGFLD(:,IJL:IJH),KDEST=NPRCIDS(IGPROC(JF)),&
     & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISREQ(IJF), &
     & KTAG=MTAGDISTGP,CDSTRING='WROUTGPGB:')  
  ENDDO

! Gather fields

  DO JF=JFLOOP,MIN(KGGMAX,JFLOOP+IFLDOUT-1),NBLKOUT
    IF( IGPROC(JF) == MYPROC )THEN
      DO JB=1,NPRGPEW
        DO JA=1,NPRGPNS
!          IF( NPROC > 1 )THEN
          CALL SET2PE(IRCV,JA,JB,0,0)
          CALL MPL_RECV(ZRCV(:,JA,JB),  &
           & KSOURCE=NPRCIDS(IRCV),KTAG=MTAGDISTGP,CDSTRING='WROUTGPGB:')  
!          ENDIF
        ENDDO
      ENDDO
    ENDIF
  ENDDO

  IF( IJF > 0)THEN
    CALL MPL_WAIT(PGGFLD(:,1),KREQUEST=ISREQ(1:IJF), &
     & CDSTRING='WROUTGPGB U.A.GP')  
  ENDIF
  IF (.NOT.LSYNCSTATS) CALL GSTATS(688,1)

! Reorder/GRIB encode and write out
  IBLK = 0
  DO JF=JFLOOP,MIN(KGGMAX,JFLOOP+IFLDOUT-1)

    IF( IGPROC(JF) == MYPROC )THEN
      IGRIBCD = KGRIBIO(1,JF)
      ILEVEL = KGRIBIO(2,JF)
      IBLK    = IBLK+1
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1916,0)
      CALL REORDER(ZFPDAT,ZRCV,IBLK,NBLKOUT)   ! Reorder grid point fields
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1916,1)
!     Prepare for calling GRIBEX
      CALL PREGRBENC(IGRIBCD,ILEVEL,'GG',CLEVT,&
       & ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,&
       & ZFPDAT)  
!     GRIB encoding
      IF(LFPOS) THEN  !TRY TO REMOVE.....
        IF (.NOT.LSYNCSTATS) CALL GSTATS(1704,0)
        CALL GRIBEX(ISEC0,ISEC1,ISEC2,SSEC2,ISEC3,SSEC3,ISEC4,&
         & ZFPDAT,ILENF,IGRIB,ILENF,IWORD,'C',IERR)  
        IF (.NOT.LSYNCSTATS) CALL GSTATS(1704,1)
      ELSE
        IF (.NOT.LSYNCSTATS) CALL GSTATS(1704,0)
        CALL GRIBEX(ISEC0,ISEC1,ISEC2,RSEC2,ISEC3,RSEC3,ISEC4,&
         & ZFPDAT,ILENF,IGRIB,ILENF,IWORD,'C',IERR)  
        IF (.NOT.LSYNCSTATS) CALL GSTATS(1704,1)
      ENDIF
      IF (IERR > 0) THEN
        WRITE(NULERR,'(A,I3)')' RETURN CODE FOR GRIBEX ',IERR
        CALL ABOR1(' PB IN WROUTGPGB (GRIBEX) ')
      ENDIF
      IGRIBCD = ISEC1(6)
      ILEVEL=ISEC1(8)

!     Send to processor responsible for outputting field
      IF( MYPROC /= IWPROC(JF) )THEN
        IF (.NOT.LSYNCSTATS) CALL GSTATS(688,0)
        ITAG=MTAGDISTGP
        ITAG2=MTAGDISTGP+1
        ISND=IWPROC(JF)
        IBUF(1)=IWORD
        IBUF(2)=IGRIBCD
        IBUF(3)=ILEVEL
        CALL MPL_SEND(IBUF(1:3), &
         & KMP_TYPE=JP_BLOCKING_STANDARD, &
         & KDEST=NPRCIDS(ISND),KTAG=ITAG,CDSTRING='WROUTGPGB:')  
        CALL MPL_SEND(IGRIB(1:IWORD), &
         & KMP_TYPE=JP_BLOCKING_STANDARD, &
         & KDEST=NPRCIDS(ISND),KTAG=ITAG2,CDSTRING='WROUTGPGB:')  
        IF (.NOT.LSYNCSTATS) CALL GSTATS(688,1)
      ENDIF
    ENDIF

!*       WRITING OUT

    IF( MYPROC == IWPROC(JF) )THEN

!     RECIEVE FIELD TO WRITE OUT

      IF( IGPROC(JF) /= MYPROC )THEN
        IF (.NOT.LSYNCSTATS) CALL GSTATS(688,0)
        ITAG=MTAGDISTGP
        ITAG2=MTAGDISTGP+1
        CALL MPL_RECV(IBUF(1:3), &
         & KSOURCE=NPRCIDS(IGPROC(JF)),KTAG=ITAG,CDSTRING='WROUTGPGB:')  
        IWORD  =IBUF(1)
        IGRIBCD=IBUF(2)
        ILEVEL =IBUF(3)
        CALL MPL_RECV(IGRIB(1:IWORD), &
         & KSOURCE=NPRCIDS(IGPROC(JF)),KTAG=ITAG2,CDSTRING='WROUTGPGB:')  
        IF (.NOT.LSYNCSTATS) CALL GSTATS(688,1)
      ENDIF

!     ACTUAL WRITING

      IF(NOUTTYPE == 2) THEN   ! Write to FDB
        WRITE(CLPAR,'(I3.3)') IGRIBCD
        IF (.NOT.LSYNCSTATS) CALL GSTATS(1733,0)
        ISTAT = ISETVALFDB(NFDBREF,'parameter',CLPAR)
        IF(CLEVT == 'SFC') THEN
          WRITE(CLEVEL,'(I4.4)') 0
        ELSE
          WRITE(CLEVEL,'(I4.4)') ILEVEL
        ENDIF
        ISTAT = ISETVALFDB(NFDBREF,'level',CLEVEL)
        ISTAT = IWRITEFDB(NFDBREF,IGRIB,IWORD)
        IF (.NOT.LSYNCSTATS) CALL GSTATS(1733,1)
        IF(ISTAT /= 0) THEN
          WRITE(NULERR,'(A,I4)') ' IWRITEFDB RETURNS ',ISTAT
          CALL ABOR1('WROUTGPGB 4.3')
        ENDIF
      ELSEIF(LSPLITOUT) THEN ! One file per field
        IFNLEN=INDEX(CLFNGG,' ')-1
        IF(CLEVT == 'SFC') THEN
          WRITE(CLGGXTRA,'(A,I3.3)') '.',IGRIBCD
          CLFLNAM=CLFNGG(1:IFNLEN)//CLGGXTRA
        ELSE
          WRITE(CLGGUXTRA,'(A,I3.3,A,I4.4)')'.',IGRIBCD,'.',ILEVEL
          CLFLNAM=CLFNGG(1:IFNLEN)//CLGGUXTRA
        ENDIF
        IF (.NOT.LSYNCSTATS) CALL GSTATS(1730,0)
        CALL PBOPEN(IUGG,CLFLNAM,CDMODE,IERR)
        IF (.NOT.LSYNCSTATS) CALL GSTATS(1730,1)
        IF( IERR /= 0 )THEN
          WRITE(NULERR,'(2A,I6)')&
           & ' WROUTGPGB: GG ERROR ON PBOPEN.2 CALL ',CLFNGG,IERR  
          CALL ABOR1(' WROUTGPGB: GG ERROR ON PBOPEN.2 CALL')
        ENDIF
        
        IF (.NOT.LSYNCSTATS) CALL GSTATS(1729,0)
        CALL PBWRITE(IUGG,IGRIB,IWORD*NINTLEN,IERR)
        IF (.NOT.LSYNCSTATS) CALL GSTATS(1729,1)
        IF (.NOT.LSYNCSTATS) CALL GSTATS(1731,0)
        CALL PBCLOSE(IUGG,IERR)
        IF (.NOT.LSYNCSTATS) CALL GSTATS(1731,1)
        IF( IERR /= 0 )THEN
          CALL ABOR1(' WROUTGPGB: GG ERROR ON PBCLOSE.1 CALL')
        ENDIF
      ELSE ! Write to single file
        IF(LFPOS .AND. NFPCT0 /= 1)THEN
          IF (.NOT.LSYNCSTATS) CALL GSTATS(1729,0)
          CALL PBWRITE(IUGG,IGRIB,IWORD*NINTLEN,IERR)
          IF (.NOT.LSYNCSTATS) CALL GSTATS(1729,1)
        ELSE
          IF (.NOT.LSYNCSTATS) CALL GSTATS(1732,0)
          CALL PPBUFFER(CLFNGG,IGRIB,IWORD)
          IF (.NOT.LSYNCSTATS) CALL GSTATS(1732,1)
        ENDIF
      ENDIF
    ENDIF
    
  ENDDO

! Before going around again and sending more fields lets wait till
! all the processor are ready, in particular those that had to do
! output

  IF( NPROC > 1 )THEN
    IF (.NOT.LSYNCSTATS) CALL GSTATS(740,0)
    CALL MPL_BARRIER(CDSTRING='WROUTGPGB:')
    IF (.NOT.LSYNCSTATS) CALL GSTATS(740,1)
  ENDIF
  
ENDDO

! Close open file (if there is one)
IF(LLOPENF) THEN
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1731,0)
  CALL PBCLOSE(IUGG,IERR)
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1731,1)
  IF( IERR /= 0 )THEN
    CALL ABOR1(' WROUTGPGB: GG ERROR ON PBCLOSE.2 CALL')
  ENDIF
ENDIF

!Make sure everyone knows when a surface parameter was last postprocessed
IF(NPROC > 1 .AND. CDLEVTYPE == 's') THEN
  CALL MPL_ALLREDUCE(NSTEPLPP,'MAX',CDSTRING='WROUTGPGB:')
ENDIF

IF (LHOOK) CALL DR_HOOK('WROUTGPGB',1,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

CONTAINS

SUBROUTINE REORDER(PRCV,PFLD,KJBLK,KBLK)

!**** *REORDER * - Routine to unpack a distributed output grid point field

!     Purpose.
!     --------
! unpack a distributed output grid point field from the required 
! processors, as per the NPRGPNS/NPRGPEW distribution.

!**   Interface.
!     ----------
!        *CALL* *REORDER *

!        Explicit arguments :
!        --------------------
!        PRCV   : global grid point field to be received
!        PFLD   : if nproc is > 1 then PFLD is the distributed field

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   NONE.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 96-03-19
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - PFLD does not contain polar values any longer, and non polar
!            values are stored from its element 1.
!    R. El Khatib : 99-12-28 remove poles rows
!        D.Dent   : 00-09-01  MPE to MPL conversion

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: KJBLK, KBLK
REAL(KIND=JPRB),INTENT(OUT)  :: PRCV (KGPTOTG)
REAL(KIND=JPRB),INTENT(IN)  :: PFLD (KGPTOTMX*KBLK,NPRGPNS,NPRGPEW)

INTEGER(KIND=JPIM) :: IERR, IGL1, IGL2, IGLOFF, ILAST, ILEN,&
 & ILOFF, IOFF, IRCV, ITAG, ILENR0,&
 & JJ, JA, JB, JGL, JLON, JOFF  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('REORDER',0,ZHOOK_HANDLE)
DO JB=1,NPRGPEW
  DO JA=1,NPRGPNS
    IF(LFPOS .AND. CFPFMT == 'GAUSS' ) THEN
      CALL SET2PE(IRCV,JA,JB,0,0)
      ILENR0=0
      IF(KJBLK > 1) THEN
        DO JJ=1,KGPTOTG
          IF( NUMPROCFP(JJ) == IRCV ) ILENR0=ILENR0+1
        ENDDO
      ENDIF
      JOFF=(KJBLK-1)*ILENR0
      ILENR0=0
      DO JJ=1,KGPTOTG
        IF( NUMPROCFP(JJ) == IRCV ) THEN
          ILENR0=ILENR0+1
          PRCV(JJ)=PFLD(JOFF+ILENR0,JA,JB)
        ENDIF
      ENDDO
    ELSE
      IGLOFF = NPTRFRSTLAT(JA)
      IGL1 = NFRSTLAT(JA)
      IGL2 = NLSTLAT(JA)
      IOFF = 0
      IF(JA > 1) THEN
        IF( NLSTLAT(JA-1) == NFRSTLAT(JA) )THEN
          ILAST = NLSTLAT(JA-1)-1
        ELSE
          ILAST = NLSTLAT(JA-1)
        ENDIF
        DO JJ=NFRSTLAT(1),ILAST
          IOFF = IOFF+NLOENG(JJ)
        ENDDO
      ENDIF
      ILEN = 0
      ILOFF = 0
      JOFF=(KJBLK-1)*NGPTOTL(JA,JB)
      DO JGL=IGL1,IGL2
        DO JLON=1,NONL(IGLOFF+JGL-IGL1,JB)
          PRCV(IOFF+ILOFF+NSTA(IGLOFF+JGL-IGL1,JB)+JLON-1) &
           & =PFLD(JOFF+ILEN+JLON,JA,JB)  
        ENDDO
        ILEN = ILEN + NONL(IGLOFF+JGL-IGL1,JB)
        ILOFF = ILOFF + NLOENG(JGL)
      ENDDO
    ENDIF
  ENDDO
ENDDO
IF (LHOOK) CALL DR_HOOK('REORDER',1,ZHOOK_HANDLE)

END SUBROUTINE REORDER

!     ------------------------------------------------------------------

END SUBROUTINE WROUTGPGB
