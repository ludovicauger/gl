      subroutine sutag


      USE YOMTAG   , ONLY : MTAGGL   ,MTAGLG   ,MTAGLM   ,MTAGML   ,
     &            MTAGMS   ,MTAGSM   ,MTAGMV   ,MTAGVH   ,MTAGLETR ,
     &            MTAGBRMX ,MTAGSPNO ,MTAGSLAG ,MTAGTIDE ,MTAGRCBDY,
     &            MTAGRCLB ,MTAGRCLBI,MTAGTIME ,MTAGPART ,MTAGDISTSP,
     &            MTAGDISTGP,MTAGMN   ,MTAGNM   ,MTAGDISTSTDC,
     &            MTAGDISTSTRO,MTAGCAIN ,MTAGCOST ,MTAGGSUM ,MTAGGLOBSI,
     &            MTAGGLOBSR,MTAGOBSEQ,MTAGOBSEQAD,MTAGNORMS,MTAGFCE  ,
     &            MTAGBDY  ,MTAGDDHRES,MTAGSYNC ,MTAGSIG  ,MTAGBRPR ,
     &            MTAGGPNORM,MTAGDDH1 ,MTAGDDH2 ,MTAGDDH3 ,MTAGDDH4 ,
     &            MTAGGETM ,MTAGGETV ,MTAGOZON ,MTAGREADVEC,MTAGERC,
     &            MTAGROB  ,MT_DISTRIBUTED_VECTOR, MTAGLCZ  ,
     &            MTAGGOM  ,MTAGFREQ ,MTAGEIGMD, MTAGKE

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
      ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------

!*       1.    Define tag identifier ranges
!              ----------------------------------------
!  Tag identifier range 1-1999 are reserved for diagnostics

! Transpositions between processor and latitude distribution of grid points

      mtaggl =  2000
      mtaglg =  4000

! Transpositions between latitude and wave distribution of Fourier coefficients

      mtaglm =  6000
      mtagml =  8000

! Transpositions between horizontal and vertical distribution of spectral coefficients

      mtagms = 10000
      mtagsm = 12000

! Transpositions used in NMI

      mtagmv = 14000
      mtagvh = 16000

! Transposition of Legendre Polynomials

      mtagletr = 18000

! Broadcasting of maximum (BROMAX)

      mtagbrmx = 20000

! Collection of spectral norms on PE0

      mtagspno = 22000

! Semi-Lagrangian communication

      mtagslag = 24000

! Collection of tidal array

      mtagtide = 26000

! Radiation course grid boundary exchange (radcbdy)

      mtagrcbdy = 28000

! Radiation course grid load balancing (radclb)

      mtagrclb  = 30000

! Radiation course grid load balancing initialisation (suecradl)

      mtagrclbi = 32000

! Collection of timing information

      mtagtime  = 34000

! Exchange of partitioning info for global view

      mtagpart  = 36000

! Transpositions of spectral coefficients between m and n distribution

      mtagmn =  38000
      mtagnm =  40000

! Gathering of global spectral data in cain.F

      mtagcain = 42000

! Gathering of spectral cost function data in evcost.F

      mtagcost = 44000

! Gathering of cost function diagnostics

      mtaggsum = 46000

! Communication of energy norms in compma.F and nmi routines

      mtagnorms = 48000

! Communication of forecast error information in suinfce.F

      mtagfce   = 50000

! Communication of global surface field in sumdfce.F

      mtagbdy   = 52000

! Communication required for grid point norm calculation

      mtaggpnorm = 54000

! Communication required in getmini.F

      mtaggetm = 56000

! Communication required in suhess.F

      mtaggetv = 58000

! Broadcasting of Pressure to Bset processor in spectral space

      mtagbrpr = 56000

! Communication of ozon data

      mtagozon = 58000

! Communication of nsec1 in Lanczos part

      mtaglcz = 60000

! Communication of gom diagnostic arrays

      mtaggom = 62000

! Communication of nmi frequencies

      mtagfreq = 64000

! Communication of Jb eigenvectors

      mtageigmd = 66000

! Communication of vertical mode energy gathering

      mtagke = 68000

! Distribution of real spectral data

      mtagdistsp = 100000

! Distribution of real grid point data

      mtagdistgp = 110000

! Distribution of MATROTC

      mtagdiststro = 200000

! Distribution of MATDILA & MATCONT

      mtagdiststdc = 210000

! Building up of global observation tables (in MKGLOBSTAB)

      mtagglobsi = 220001
      mtagglobsr = 220002

! Passing of observation equivalents (MPOBSEQ,MPOBEQAD)

      mtagobseq = 230000
      mtagobseqad = 230001

! Communication of DDH restart data

      mtagddhres = 240000

! Synchronisation between pairs of processors

      mtagsync  = 300000

! Signal flag communication to all processors 

      mtagsig   = 310000

!  Communication within DDH package

      mtagddh1 = 320000
      mtagddh2 = 330000
      mtagddh3 = 340000
      mtagddh4 = 350000

!  Communication in var/readvec

      mtagreadvec = 360000

!  Distributed vectors

      mt_distributed_vector = 370000

!  Communication in obs_preproc/suercoob

      mtagerc = 380000

!  Communication in obs_preproc/rd_obs_boxes

      mtagrob = 390000


      return
      end
