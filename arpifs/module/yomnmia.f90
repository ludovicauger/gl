      MODULE YOMNMIA

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------
!*    Normal Mode Initialization control (YOMNMI part A)

! ----------  ARRAYS : ------------------
!  FILTR :  cut-off adim. array of frequencies defining Rossby modes :
!           |FREQ| < FILTR(KVMO). Each vertical mode should have a different
!           cut-off value, also depending on the number of vertical modes of
!           the model (determining different values of equivalent height).

! ----------  GENERAL CONTROLS ----------
!  NITNMI  : number of required iterations of non linear normal mode init.

!  NVMOD   : NUMBER OF VERTICAL MODES (MULTI-LEVEL MODEL)
!  NVMODM  : MAXIMUM NUMBER OF VERTICAL MODES TO BE USED (NMI uses
!            NVMOD modes but 3D-var uses NVMODF, for example)
!  NVMODPP : NUMBER OF VERTICAL MODES ON THIS PE (DISTRIBUTED MEMORY)

!  ------------- Variational analysis options ---------------
!  The following switches are controlled by the internal switch
!  LFLTBAL, and are used by 3D/4D var for filtering.
!  IF LFLTBAL=.FALSE. (the normal case for NMI) they have no effect.

!  NVMODF : For vertical modes 1 through NVMODF, Hough modes used
!           will be those associated with that vertical mode.
!           Beyond NVMODF the Hough modes associated with NVMODF will
!           be used for all further modes: NVMODF+1 through to NVMOD.
!  NVMODF1: Projection amplitudes for vertical modes 1 through NVMODF1
!           will take their full values.
!           Projection amplitudes will be linearly reduced between their
!           full values at NVMODF1 and zero at NVMODF2.
!  NVMODF2: Projection amplitudes at NVMODF2 and beyond are set to zero.
!  NVMODJB: Number of vertical modes used for Jb (NVMODJB = NVMODF2-1)
!  NVMODJBPP: Number of vertical modes used for Jb on this PE
! -------------------------------------------------------------------

!  NLEX  :  Total Wavenumber beyond which implicit NMI is carried out

! ----------  DIABATIC TENDENCIES -------
!  NACUMTS  time step from which to start accumulating diabatic
!           tendencies
!  NACUMTF  time step at which to finish  accumulating diabatic
!           tendencies
!  RTACUMT  time step for integration during which diabatic tendencies
!           are accumulated
!  NFILTM:  Maximum zonal wavenumber for inclusion of diabatic tendencies.
!  NFILTN:  Maximum total wavenumber for inclusion of diabatic tendencies.
!  NFILTV:  Subset of vertical modes to be used for projections of diab. tend.
!  FILTPRD: Period below which diabatic tendencies will not be considered
!  NOPTEME: Option for filtering if the diabatic scheme of EMERAUDE is used
!           At the last iteration, total tendencies are projected :
! 1: on implicit and explicit comp. 2: on explicit comp. 3: according to LTYPDB
!  NOPTDIA: Options for diabatic scheme
!  1,2 : triangular truncation for diabatic tendencies : n<=NFILTN
!  3,4 : rhomboidal truncation for diabatic tendencies : n-m<=NFILTN
!  1,3 : the tidal file contains tendencies (m=1,2 n<=NXMAX)
!  2,4 : the tidal file contains normalized increments (m=1,2 n-m<=NTIDL Grav)

! ----------  CONTROL OF TIDALS ---------
!  NTIDLEN  current time-length of tidal array TIDE
!  NVMODT   number of vertical modes in tidal file TIDE
!  NTIDL    (number of meridional wavenumbers - 1) used in tidal file
!           : m=1 and 2 ;  n-m = 0 , ... , NTIDL.
!  NTIDMAX  maximum length of tidal file (number of DAYS, data every 6h)
!  NTIDMIN  minimum length of tidal file for which tidal are really excluded
!           (number of CYCLES, with a rate of 4 cycles per day).
!  NOPTMAR  definition of tidal waves: 1. original  2. another (see SUMODE3)
!  CNMTIDE: pathname of "old" tidal file (ECMWF)
!  NXTIDE : second dimension of arrays TIDE and TIDET
!    NXTIDE=6*(2*NXMAX-1) if NOPTDIA=1,3    NXTIDE=8*(NTIDL+1) if NOPTDIA=2,4

! ----------  LOGICAL SWITCHES  ---------
! **** general ****
!  LNOINI:  TRUE provided nothing relative to initialization is required :
!                LNMIRQ = LJCNMI = LNPROJ = LCONMO = FALSE
!  LNMIRQ:  TRUE if normal mode initialization  required
!  LNMI :  TRUE if linear normal mode init. req.
!  LNLNMI:  TRUE if non-linear normal mode init. req.
!  LRPIMP:  TRUE for partially implicit initialization
!  LTRANS:  TRUE if NMI req. on TRANSFORMED sphere (otherwise on GEOGRAPHIC)
!  LSPNDG:  TRUE if NMI spectral diagnostics req. (CALL SPNORM)
!  LRGENE:  TRUE if NMI energy diagnostics req. (energy in grav. components)
!  LRSPSL:  TRUE for restoring surface pressure after all but last iteration.
!  LICONV:  if TRUE, another, dummy, iteration is performed to test convergence
!  LINITER: TRUE during initialization, FALSE at other times
!  LNMIFF:  TRUE if frequency filtering is used in initialization
!  LEULNMI: TRUE if Eulerian tendencies are used in "Machenhauer" steps
!  LASSI  : TRUE if adiabatic NMI of small scales only (after interpolation
!                   of [3DVAR] analysis to lower resolution)

! **** diabatic ****
!  LSTDNMI  switch for standard NMI, (viaCNMI;) must be TRUE if diabatic NMI
!  LNMIDB   TRUE for diabatic initialization
!  LACUMTND TRUE during accumulation of diabatic tendencies
!  LTIDCEP  TRUE if the CEPMMT scheme is required.
!  LTIDEME  TRUE if the French EMERAUDE (Geleyn et al.) scheme is required.

! **** tides ****
!  LEXTIDE  TRUE if exclusion  of tidal signal during initialization required
!  LTIDEDG  TRUE if diagnostic of tidal signal during initialization required
!                   (this is an internal variable used between NNMI3 and MOPRJ).

! **** options ****
!  LCONMO : TRUE to compute explicit normal modes ; if FALSE , arrays are read
!           on files, unless LRPIMP=.TRUE. and NLEX=0 (pure implicit scheme)
!  LCOIMP : TRUE if the IMPLICIT NMI help arrays         must be computed.
!  LCOTYGR: TRUE if the subset of Gravity/Rossby index   must be computed.
!  LCOTYDB: TRUE if the subset of diab. components index must be computed.
!  LCOTYTD: TRUE if the subset of tidal components index must be computed.
!  LNMIPR : TRUE if the frequencies of explicit modes must be printed

!  ---------   THE FOLLOWING OPTIONS ARE FOR DIAGNOSTIC PURPOSES ------
!                  TO USE, SET LNMIRQ = .FALSE.
!  LNPROJ:  TRUE for projection of fields onto normal modes
!  LRPROJ:  TRUE for projection of fields onto Rossby modes
!  LGPROJ:  TRUE for projection of fields onto inertia-gravity modes
!  LFLTBAL  TRUE for specific Hough filtering for variational analysis
!                see also NVMODF, NVMODF1, NVMODF2
!    The number of vertical modes to project onto can be controlled
!    by NVMOD (see above).
!  LIFILT:  TRUE for projection onto a subset of modes controlled by:
!           NFILTM, NFILTN, FILTPRD (see above).


      REAL FILTR(50) 
      CHARACTER CNMTIDE*120 

      INTEGER NLEX 
      INTEGER NITNMI 
      INTEGER NVMODF 
      INTEGER NVMODF1 
      INTEGER NVMODF2 
      INTEGER NVMODM 
      INTEGER NVMOD 
      INTEGER NACUMTS 
      INTEGER NACUMTF 
      INTEGER NTIDLEN 
      INTEGER NVMODT 
      INTEGER NTIDL 
      INTEGER NTIDMAX 
      INTEGER NTIDMIN 
      INTEGER NFILTM 
      INTEGER NFILTN 
      INTEGER NFILTV 
      INTEGER NOPTMAR 
      INTEGER NOPTEME 
      INTEGER NOPTDIA 
      INTEGER NXTIDE 
      INTEGER NVMODPP 
      INTEGER NVMODJB 
      INTEGER NVMODJBPP 
      REAL RTACUMT 
      REAL FILTPRD 
      LOGICAL LNMIRQ 
      LOGICAL LNMI 
      LOGICAL LNLNMI 
      LOGICAL LSTDNMI 
      LOGICAL LNMIDB 
      LOGICAL LEXTIDE 
      LOGICAL LTIDEDG 
      LOGICAL LTIDCEP 
      LOGICAL LTIDEME 
      LOGICAL LINITER 
      LOGICAL LACUMTND 
      LOGICAL LRPIMP 
      LOGICAL LNPROJ 
      LOGICAL LRPROJ 
      LOGICAL LGPROJ 
      LOGICAL LFLTBAL 
      LOGICAL LIFILT 
      LOGICAL LTRANS 
      LOGICAL LSPNDG 
      LOGICAL LRGENE 
      LOGICAL LRSPSL 
      LOGICAL LCONMO 
      LOGICAL LCOIMP 
      LOGICAL LCOTYGR 
      LOGICAL LCOTYDB 
      LOGICAL LCOTYTD 
      LOGICAL LNOINI 
      LOGICAL LICONV 
      LOGICAL LNMIPR 
      LOGICAL LEULNMI 
      LOGICAL LNMIFF 
      LOGICAL LASSI 


!     ------------------------------------------------------------------
      END MODULE YOMNMIA
