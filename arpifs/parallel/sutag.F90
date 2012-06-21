subroutine sutag


#include "tsmbkind.h"

USE YOMTAG   , ONLY : MTAGGL   ,MTAGLG   ,MTAGLM   ,MTAGML   ,&
            &MTAGMS   ,MTAGSM   ,MTAGMV   ,MTAGVH   ,MTAGLETR ,&
            &MTAGBRMX ,MTAGSPNO ,MTAGSLAG ,MTAGTIDE ,MTAGRCBDY,&
            &MTAGRCLB ,MTAGRCLBI,MTAGTIME ,MTAGPART ,MTAGDISTSP,&
            &MTAGDISTGP,MTAGMN   ,MTAGNM   ,MTAGDISTSTDC,&
            &MTAGDISTSTRO,MTAGCAIN ,MTAGCOST ,MTAGGSUM ,MTAGGLOBSI,&
            &MTAGGLOBSR,MTAGOBSEQ,MTAGOBSEQAD,MTAGNORMS,MTAGFCE  ,&
            &MTAGBDY  ,MTAGDDHRES,MTAGSYNC ,MTAGSIG  ,MTAGBRPR ,&
            &MTAGGPNORM,MTAGDDH1 ,MTAGDDH2 ,MTAGDDH3 ,MTAGDDH4 ,&
            &MTAGGETM ,MTAGGETV ,MTAGOZON ,MTAGREADVEC,MTAGERC,&
            &MTAGROB  ,MT_DISTRIBUTED_VECTOR, MTAGLCZ  ,&
            &MTAGGOM  ,MTAGFREQ ,MTAGEIGMD, MTAGKE, MTAGDISTFO

#ifdef DOC

!**** *SUTAG* - Set up tag identifiers used in message passing communication

!     Purpose.
!     --------
!        Set up tag identifiers used in message passing communication

!**   Interface.
!     ----------
!        *CALL* *SUTAG

!        Explicit arguments :  NONE
!        --------------------

!        Implicit arguments :  NONE
!        --------------------
!     Method.
!     -------

!     Externals.
!     ----------
!         NONE

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-03-15
!        D. Paradis : 96-11-06 Addition of tag MTAGBRPR
!        Modified 99-02-17 by K. YESSAD: options LRETCFOU, LWRTCFOU.
!        Modified 00-09-01 by D. Dent  : tags restricted to less than 32767

IMPLICIT NONE
------------------------------------------------------------------
#endif


!     ------------------------------------------------------------------

!*       1.    Define tag identifier ranges
!              ----------------------------------------
!  Tag identifier range 1-1999 are reserved for diagnostics

! Transpositions between processor and latitude distribution of grid points

mtaggl =  200
mtaglg =  400

! Transpositions between latitude and wave distribution of Fourier coefficients

mtaglm =  600
mtagml =  800

! Transpositions between horizontal and vertical distribution of spectral coefficients

mtagms = 1000
mtagsm = 1200

! Transpositions used in NMI

mtagmv = 1400
mtagvh = 1600

! Transposition of Legendre Polynomials

mtagletr = 1800

! Broadcasting of maximum (BROMAX)

mtagbrmx = 2000

! Collection of spectral norms on PE0

mtagspno = 2200

! Semi-Lagrangian communication

mtagslag = 2400

! Collection of tidal array

mtagtide = 2600

! Radiation course grid boundary exchange (radcbdy)

mtagrcbdy = 2800

! Radiation course grid load balancing (radclb)

mtagrclb  = 3000

! Radiation course grid load balancing initialisation (suecradl)

mtagrclbi = 3200

! Collection of timing information

mtagtime  = 3400

! Exchange of partitioning info for global view

mtagpart  = 3600

! Transpositions of spectral coefficients between m and n distribution

mtagmn =  3800
mtagnm =  4000

! Gathering of global spectral data in cain.F

mtagcain = 4200

! Gathering of spectral cost function data in evcost.F

mtagcost = 4400

! Gathering of cost function diagnostics

mtaggsum = 4600

! Communication of energy norms in compma.F and nmi routines

mtagnorms = 4800

! Communication of forecast error information in suinfce.F

mtagfce   = 5000

! Communication of global surface field in sumdfce.F

mtagbdy   = 5200

! Communication required for grid point norm calculation

mtaggpnorm = 5400

! Communication required in getmini.F

mtaggetm = 5600

! Communication required in suhess.F

mtaggetv = 5800

! Broadcasting of Pressure to Bset processor in spectral space

mtagbrpr = 5600

! Communication of ozon data

mtagozon = 5800

! Communication of nsec1 in Lanczos part

mtaglcz = 6000

! Communication of gom diagnostic arrays

mtaggom = 6200

! Communication of nmi frequencies

mtagfreq = 6400

! Communication of Jb eigenvectors

mtageigmd = 6600

! Communication of vertical mode energy gathering

mtagke = 6800

! Distribution of real spectral data

mtagdistsp = 10000

! Distribution of real grid point data

mtagdistgp = 11000

! Distribution of MATROTC

mtagdiststro = 20000

! Distribution of MATDILA & MATCONT

mtagdiststdc = 21000

! Building up of global observation tables (in MKGLOBSTAB)

mtagglobsi = 22001
mtagglobsr = 22002

! Passing of observation equivalents (MPOBSEQ,MPOBEQAD)

mtagobseq = 23000
mtagobseqad = 23001

! Communication of DDH restart data

mtagddhres = 24000

! Synchronisation between pairs of processors

mtagsync  = 25000

! Signal flag communication to all processors 

mtagsig   = 26000

!  Communication within DDH package

mtagddh1 = 27000
mtagddh2 = 28000
mtagddh3 = 29000
mtagddh4 = 30000

!  Communication in var/readvec

mtagreadvec = 31000

!  Distributed vectors

mt_distributed_vector = 32000

!  Communication in obs_preproc/suercoob

mtagerc = 32100

!  Communication in obs_preproc/rd_obs_boxes

mtagrob = 32200

!  Communication for Fourier coefficients of transmission coefficients.

MTAGDISTFO=32300

return
end subroutine sutag
