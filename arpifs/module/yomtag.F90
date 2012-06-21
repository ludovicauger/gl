MODULE YOMTAG


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!*    Tag identifiers used in message passing communication

! MTAGGL: tag for transpositions done in TRGTOL.
! MTAGLG: tag for transpositions done in TRLTOG.
! MTAGLM: tag for transpositions done in TRLTOM.
! MTAGML: tag for transpositions done in TRMTOL.
! MTAGMS: tag for transpositions done in TRMTOS.
! MTAGSM: tag for transpositions done in TRSTOM.
! MTAGMV: tag for transpositions done in TRMTOV.
! MTAGVH: tag for transpositions done in TRVTOH.
! MTAGMN: tag for transpositions done in TRMTON.
! MTAGNM: tag for transpositions done in TRNTOM.
! MTAGLETR: tag for communications done in SUTRLE.
! MTAGBRMX: tag for communications done in BROMAX.
! MTAGSPNO: tag for communications done in COMMSPNORM and COMMSPNORM1.
! MTAGSLAG: tag for halo constitution (horizontal interpolations
!  in the semi-Lagrangian scheme, the observation interpolator or FULLPOS).
! MTAGTIDE: tag for communications done in COMMTIDE.
! MTAGRCBDY: tag for communications done in RADCBDY (ECMWF physics).
! MTAGRCLB: tag for communications done in RADCLB (ECMWF physics).
! MTAGRCLBI: tag for communications done in SUECRADL (ECMWF physics).
! MTAGTIME: tag for communications done in COMMTIM.
! MTAGPART: tag for communications done in DICOMOUT and GATHFLNM.
! MTAGDISTSP: tag for communications done in DISSPEC, DISSPEC0 and DIWRSPE.
! MTAGDISTGP: tag for communications done in
!  DISGRID, DISGRID_C, DISGRIDFP, DIWRGRFP, DIWRGRID, IRCVGPF, IRCVGPFFP,
!  ISNDGPF, ISNDGPFFP, ORCVGPF, ORCVGPFFP, OSNDGPF, OSNDGPFFP.
! MTAGDISTSTDC: tag for communications done in DISSTDC.
! MTAGDISTSTRO: tag for communications done in DISSTRO.
! MTAGCAIN: tag for communications done in GATHERSPA.
! MTAGCOST: tag for communications done in
!  GATHERCOST1, GATHERCOST2, GATHERCOSTO and GATHERJCVERT.
! MTAGGSUM: tag for communications done in CASND1, CASNDR1 and GATHERSUM.
! MTAGGLOBSI: tag for communications done in CAEXCO and CAUPDO.
! MTAGGLOBSR: tag for communications done in CAEXCO and CAUPDO.
! MTAGOBSEQ: tag for communications done in MPOBSEQ.
! MTAGOBSEQAD: tag for communications done in MPOBSEQAD.
! MTAGNORMS: tag for communications done in RECVNORMS and SENDNORMS.
! MTAGFCE: tag for communications done in
!  COMMFCE1, COMMFCE2, COMMJBBAL and COMMJBDAT.
! MTAGBDY: tag for communications done in GATHERBDY.
! MTAGSYNC: (unused).
! MTAGSIG: tag for communications done in SIGCHECK.
! MTAGBRPR: tag for communications done in BRPTOB and GATHERT.
! MTAGGPNORM: tag for communications done in GPNORM1.
! MTAGDDHRES: tag for communications done in DDHRCV and DDHSND.
! MTAGDDH1: tag for communications done in DISTDDH.
! MTAGDDH2: tag for communications done in DLADDH.
! MTAGDDH3: tag for communications done in DMADDH.
! MTAGDDH4: tag for communications done in DRESDDH.
! MTAGGETM: tag for communications done in GETMINI.
! MTAGGETV: tag for communications done in SUHESS.
! MTAGOZON: tag for communications done in UPDO3CH.
! MTAGREADVEC: tag for communications done in READVEC.
! MTAGERC: tag for communications done in SUERCOOB.
! MTAGROB: tag for communications done in RD_OBS_BOXES.
! MT_DISTRIBUTED_VECTOR: tag for communications done in SUMPINI.
! MTAGLCZ: tag for communications done in COMMNSEC1.
! MTAGGOM: tag for communications done in GATHERGOM.
! MTAGFREQ: tag for communications done in GATHERFREQ.
! MTAGEIGMD: tag for communications done in GATHEREIGMD.
! MTAGKE: tag for communications done in VMODEENERGY.
! MTAGDISTFO: tag for communications done in DISFOU and DIWRFOU.


!      YOMTAG

INTEGER_M :: MTAGGL
INTEGER_M :: MTAGLG
INTEGER_M :: MTAGLM
INTEGER_M :: MTAGML
INTEGER_M :: MTAGMS
INTEGER_M :: MTAGSM
INTEGER_M :: MTAGMV
INTEGER_M :: MTAGVH
INTEGER_M :: MTAGLETR
INTEGER_M :: MTAGBRMX
INTEGER_M :: MTAGSPNO
INTEGER_M :: MTAGSLAG
INTEGER_M :: MTAGTIDE
INTEGER_M :: MTAGRCBDY
INTEGER_M :: MTAGRCLB
INTEGER_M :: MTAGRCLBI
INTEGER_M :: MTAGTIME
INTEGER_M :: MTAGPART
INTEGER_M :: MTAGDISTSP
INTEGER_M :: MTAGDISTGP
INTEGER_M :: MTAGMN
INTEGER_M :: MTAGNM
INTEGER_M :: MTAGDISTSTDC
INTEGER_M :: MTAGDISTSTRO
INTEGER_M :: MTAGCAIN
INTEGER_M :: MTAGCOST
INTEGER_M :: MTAGGSUM
INTEGER_M :: MTAGGLOBSI
INTEGER_M :: MTAGGLOBSR
INTEGER_M :: MTAGOBSEQ
INTEGER_M :: MTAGOBSEQAD
INTEGER_M :: MTAGNORMS
INTEGER_M :: MTAGFCE
INTEGER_M :: MTAGBDY
INTEGER_M :: MTAGDDHRES
INTEGER_M :: MTAGSYNC
INTEGER_M :: MTAGSIG
INTEGER_M :: MTAGBRPR
INTEGER_M :: MTAGGPNORM
INTEGER_M :: MTAGDDH1
INTEGER_M :: MTAGDDH2
INTEGER_M :: MTAGDDH3
INTEGER_M :: MTAGDDH4
INTEGER_M :: MTAGGETM
INTEGER_M :: MTAGGETV
INTEGER_M :: MTAGOZON
INTEGER_M :: MTAGREADVEC
INTEGER_M :: MTAGERC
INTEGER_M :: MTAGROB
INTEGER_M :: MT_DISTRIBUTED_VECTOR
INTEGER_M :: MTAGLCZ
INTEGER_M :: MTAGGOM
INTEGER_M :: MTAGFREQ
INTEGER_M :: MTAGEIGMD
INTEGER_M :: MTAGKE
INTEGER_M :: MTAGDISTFO

END MODULE YOMTAG
