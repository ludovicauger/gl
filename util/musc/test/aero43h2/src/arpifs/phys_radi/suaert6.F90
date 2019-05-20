SUBROUTINE SUAERT6(NULOUT)
!     ==================================================================
!     Purpose:
!     --------
!     Initialise aerosol optical properties in module YOAERT6,
!     used by AERO_RT6 for six aerosol classes at 550nm

!     Author:      Kristian P. Nielsen,                       2012-02-24
!     Updates:     Laura Rontu,                               2014-09-09
!                  original separate setup routine                             
!     ==================================================================

USE PARKIND1  ,ONLY :   JPIM , JPRB
USE YOMHOOK   ,ONLY :   LHOOK,   DR_HOOK

USE YOAERT6   ,ONLY :   ZBETA,  ZSSA,  ZG,  Z550FACT, ZRH,      &
    &                   ZBETAB, ZSSAB, ZGB, Z550FACB

IMPLICIT NONE
INTEGER(KIND=JPIM) :: NULOUT

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SUAERT6',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------
!     Aerosol optical properties:
!     ------------------------------------------------------------------
      ZBETA = 0.0_JPRB
      ZBETAB = 0.0_JPRB
      ZSSA = 0.0_JPRB
      ZSSAB = 0.0_JPRB
      ZG = 0.0_JPRB
      ZGB = 0.0_JPRB
      Z550FACT = 0.0_JPRB
      Z550FACB = 0.0_JPRB

!     'inso:' Insoluble aerosols (GADS)
      ZBETA(1,:)  = (/ 0.218565, 0.137476 /)  ! [m^2/g]
      ZSSA(1,:)   = (/ 0.765039, 0.601805 /) 
      ZG(1,:)     = (/ 0.817110, 0.710931 /)
      Z550FACT(1) = 1.02387
!     'mitr:' Transported mineral aerosols (GADS)
      ZBETA(2,:) = (/ 0.273342, 0.151807 /)  ! [m^2/g]
      ZSSA(2,:)  = (/ 0.854170, 0.400537 /)
      ZG(2,:)    = (/ 0.755570, 0.522034 /)
      Z550FACT(2) = 1.04142
!     'soot:' Soot aerosols (GADS)
      ZBETA(3,:) = (/ 7.41685,  0.355438 /)  ! [m^2/g]
      ZSSA(3,:)  = (/ 0.158638, 0.000463651 /)
      ZG(3,:)    = (/ 0.284401, 0.0122183 /)
      Z550FACT(3) = 0.800593

      ZRH        = (/      .00,      .50,      .70,      .80, &
     &                     .90,      .95,      .98,      .99 /)

!     'ssam:' Sea salt accumulation mode aerosols (GADS)
      ZBETAB(:,1,1)=(/1.18894 , 1.24767 , 1.19316 , 1.12830 , &
     &                0.987783, 0.829798, 0.626795, 0.498621 /)
      ZBETAB(:,1,2)=(/0.0959257,0.186402, 0.208070, 0.222948, &
     &                0.245356, 0.264140, 0.277615, 0.277409 /)
      Z550FACB(:,1)=(/0.928714, 0.973146, 0.985431, 0.997789,  &
                      1.01569 , 1.03074 , 1.03889 , 1.03901  /)
!     'waso:' Water soluble aerosols (GADS)
      ZBETAB(:,2,1)=(/2.18045 , 2.39876 , 2.47506 , 2.44193 , &
     &                2.66931 , 2.78642 , 2.88794 , 2.91565  /)
      ZBETAB(:,2,2)=(/0.0651782,0.0816819,0.0865591,0.0867630, &
     &                0.0968336,0.102770, 0.111334, 0.116781 /)
      Z550FACB(:,2)=(/0.748216, 0.749847, 0.750678, 0.751641, &
     &                0.753787, 0.757447, 0.763561, 0.768895 /)
!     'suso:' Sulfate aerosols (GADS)
      ZBETAB(:,3,1)=(/2.36853 , 2.73302 , 2.77470 , 2.78250 , &
     &                2.72822 , 2.61856 , 2.38176 , 2.13332  /)
      ZBETAB(:,3,2)=(/0.289169, 0.219313, 0.203475, 0.195528, &
     &                0.184584, 0.181913, 0.187181, 0.195999 /)
      Z550FACB(:,3)=(/0.758464, 0.776625, 0.785233, 0.792735, &
                      0.806808, 0.826957, 0.858973, 0.887552 /)
!     'ssam:' Sea salt accumulation mode aerosols (GADS)
      ZSSAB(:,1,1)=(/ 1.00000 , 1.00000 , 1.00000 , 1.00000 , &
     &                1.00000 , 1.00000 , 1.00000 , 1.00000  /)
      ZSSAB(:,1,2)=(/ 0.824890, 0.630258, 0.626573, 0.628284, &
     &                0.638036, 0.652794, 0.675380, 0.689024 /)
!     'waso:' Water soluble aerosols (GADS)
      ZSSAB(:,2,1)=(/ 0.916111, 0.948301, 0.958608, 0.966070, &
     &                0.976818, 0.984924, 0.991518, 0.994280 /)
      ZSSAB(:,2,2)=(/0.0999121, 0.104383, 0.111695, 0.119471, &
     &                0.136323, 0.158137, 0.191728, 0.216328 /)
!     'suso:' Sulfate aerosols (GADS)
      ZSSAB(:,3,1)=(/ 1.00000 , 1.00000 , 1.00000 , 1.00000 , &
     &                1.00000 , 1.00000 , 1.00000 , 1.00000  /)
      ZSSAB(:,3,2)=(/ 0.069275, 0.115837, 0.142292, 0.165526, &
     &                0.211532, 0.270833, 0.351815, 0.413263 /)
!     'ssam:' Sea salt accumulation mode aerosols (GADS)
      ZGB(:,1,1) = (/ 0.699096, 0.775910, 0.783891, 0.788802, &
     &                0.795978, 0.802161, 0.810555, 0.817907 /)
      ZGB(:,1,2) = (/ 0.492082, 0.607727, 0.634803, 0.655828, &
     &                0.691486, 0.726592, 0.769390, 0.796152 /)
!     'waso:' Water soluble aerosols (GADS)
      ZGB(:,2,1) = (/ 0.577887, 0.634412, 0.653226, 0.667687, &
     &                0.690681, 0.711475, 0.733458, 0.745267 /)
      ZGB(:,2,2) = (/ 0.176894, 0.204529, 0.217431, 0.228672, &
     &                0.251577, 0.277865, 0.313246, 0.338383 /)
!     'suso:' Sulfate aerosols (GADS)
      ZGB(:,3,1) = (/ 0.686735, 0.746307, 0.758422, 0.766061, &
     &                0.776541, 0.785336, 0.792863, 0.796417 /)
      ZGB(:,3,2) = (/ 0.198852, 0.285267, 0.314108, 0.335965, &
     &                0.372637, 0.416231, 0.473913, 0.519310 /)

      WRITE(NULOUT,*) 'SETUP IN SUAERT6:'
      WRITE(NULOUT,*) 'ZSSA ',ZSSA
      WRITE(NULOUT,*) 'ZBETA ',ZBETA
      WRITE(NULOUT,*) 'ZG ',ZG
      WRITE(NULOUT,*) 'Z550FACT ',Z550FACT
      WRITE(NULOUT,*) 'ZRH ',ZRH
      WRITE(NULOUT,*) 'ZSSAB ',ZSSAB
      WRITE(NULOUT,*) 'ZBETAB ',ZBETAB
      WRITE(NULOUT,*) 'ZGB ',ZGB
      WRITE(NULOUT,*) 'Z550FACB ',Z550FACB

IF (LHOOK) CALL DR_HOOK('SUAERT6',1,ZHOOK_HANDLE)
END SUBROUTINE SUAERT6
