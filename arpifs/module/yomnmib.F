      MODULE YOMNMIB

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------
!*    Normal Mode Initialization control (YOMNMI part B)

! ----------  ARRAYS : ------------------
!  LTYPGR:  logical array to denote a Gravity (TRUE) or a Rossby (FALSE)
!           component. A Rossby component is defined by : |FREQ(J,JK)| < FILTER.
!  LTYPDB:  logical array to define the subset of HOUGH components to be used
!           in diabatic NMI array : FILT (TRUE if to be used).
!  LTYPTD:  logical array to define the subset of HOUGH components to be used
!           in tidal files TIDE and TIDET (TRUE if it is a tidal component).
!  FREQ  :  eigen-values for normal modes
!  FREQ2 :  eigen-values for normal modes
!  FILT  :  normal-mode projections of filtered physical tendencies
!  TIDE  :  time series of selected gravity Hough components (diurnal and semi-
!           diurnal tidal signals) of total tendencies (dyn. + phys.).
!           ==>  for the 2nd and 3th zonal modes (m=1 and 2) for NVMODT vertical
!    case NOPTDIA= 1 or 3 (ARPEGE)
!           ==>  modes :  6 * [   NXMAX   +  NXMAX-1  ]  =  6 * ( 2*NXMAX - 1 )
!    case NOPTDIA= 2 or 4 (IFS)
!           ==>  modes :  4 * [  NTIDL+1  +  NTIDL+1  ]  =  8 * ( NTIDL+1 )
!                                -------     -------
!                                  m=1         m=2
!  TIDET :  tidal signal diagnosed at time T, or time-filtered tidal signal to
!           be exluded in NMI scheme.
!      LOGICAL LTYPGR(6*NXPEC, NVMODM)
!      LOGICAL LTYPDB(6*NXPEC, NVMODM)
!      LOGICAL LTYPTD(6*(2*NXMAX-1))
!      REAL  FREQ (3*NXPEC, NVMODM)
!      REAL  FREQ2(6*NXPEC, NVMODM)
!      REAL  FILT (6*NXPEC, NVMODM)
!      REAL  TIDET(NVMODT, NXTIDE)
!      REAL  TIDE (NVMODT, NXTIDE, 4*NTIDMAX)

!*******************************************************************************
! N.B. If NOPTDIA=2 or 4, the objects in the tidal file (-> TIDE, TIDET) are
!      not in fact the tendencies themselves, but the initialization increments
!      which would be induced by these tendencies. Moreover, to maintain
!      consistency with the "universal" character of the old operational tidal
!      file, the modal coefficients are scaled by SQRT(SIVP(KVMO).
!*******************************************************************************
!   -----------------------------------------------

      LOGICAL,ALLOCATABLE:: LTYPGR(:,:) 
      LOGICAL,ALLOCATABLE:: LTYPDB(:,:) 
      LOGICAL,ALLOCATABLE:: LTYPTD(:) 
      REAL,ALLOCATABLE:: FREQ(:,:) 
      REAL,ALLOCATABLE:: FREQ2(:,:) 
      REAL,ALLOCATABLE:: FILT(:,:) 
      REAL,ALLOCATABLE:: TIDET(:,:) 
      REAL,ALLOCATABLE:: TIDE(:,:,:) 




!     ------------------------------------------------------------------
      END MODULE YOMNMIB
