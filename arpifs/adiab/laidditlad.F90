SUBROUTINE LAIDDITLAD(KPROMA,KPROMB,KSTART,KPROF,KFLEV,&
 & KFLDN,KFLDX,KFLD,KSEP,KMAP,PSIGN,LDVECADIN,&
 & PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,PFUN5,KL0,&
 & KINC,PZINC,KDIM,PXSL,PXSL5,PXF,PXF5)  

USE YOMSLREP, ONLY : LSLADREP
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

#ifdef DOC
!**** *LAIDDITLAD - semi-LAgrangian scheme:    (adjoint version)
!                 BI-dimensional 12 points interpolations.
!     N.B.: Not to be confused with LAIDDIAD, which is used when the
!     interpolation point is NOT a function of the control variable!

!     Purpose.
!     --------
!       Performs bi-dimensional 12 points interpolations.

!**   Interface.
!     ----------
!        *CALL* *LAIDDITLAD(KPROMA,KPROMB,KSTART,KPROF,KFLEV
!                      ,KFLDN,KFLDX,KFLD,KSEP,KMAP,PSIGN,LDVECADIN
!                      ,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,PFUN5,KL0
!                      ,KINC,PZINC,KDIM,PXSL,PXSL5,PXF,PXF5)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension for grid-point quantities.
!          KPROMB  - horizontal dimension for interpolation point
!                    quantities.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KFLEV   - vertical dimension.
!          KFLDN   - number of the first field.
!          KFLDX   - number of the last field.
!          KFLD    - field offset in semi-lagrangian buffer.
!          KSEP    - vertical separation for updates.
!          KMAP    - mapping array for bit reproducibility
!          PSIGN   - sign (+ or -) to be applied to point (symmetric/
!                    antisymmetric properties at polar latitudes)
!          LDVECADIN - switch for scalar adjoint interpolation.
! ----------------------- trajectory variables ----------------------------
!          PDLAT5  - latitudinal distance
!          PCLA5   - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO5   - weights (distances) for horizontal cubic interpolation
!                    on a same longitude.
!          PFUN5   - precomputed functions of PDLO5.
! -------------------------------------------------------------------------
!          KL0     - indices of the four western points
!                    of the 16 points interpolation grid.
!          KDIM    - first dimension of KINC and PZINC
!          PXF     - interpolated variable.
!          PXSL5   - semi-lagrangian variable.   (trajectory)

!        OUTPUT:
!          KINC    - addresses for increments.
!          PZINC   - increments (saved for later).
!          PXF5    - interpolated variable.    (trajectory)

!        INPUT/OUTPUT:
!          PDLAT   - latitudinal distance [not used, not changed]
!          PCLA    - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO    - weights (distances) for horizontal cubic interpolation
!                    on a same longitude.
!          PXSL    - semi-lagrangian variable.  

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        No external.
!        Called by LARCINAD, LARCIN2AD

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!      Original : 98/10/16.
!      Modified 99-11-16 by C. Temperton: correct vectorization!      
!      Modified 00-02-04 by C. Temperton: KINC array transposed.
!      Modified 00-02-09 by C. Temperton: KSEP introduced.
!      Modified 00-02-17 by C. Temperton: more optimization....
!      Modified 00-03-01 by C. Temperton: precompute functions (PFUN5).
!      Modified 00-07-11 by G. Mozdzynski: bit reproducibility support
!      Modified 01-02-27 by C. Temperton: LVECADIN option.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

! * DUMMY:
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLD 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSEP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KMAP(KPROMB,12,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSIGN(KPROMB,12,KFLEV) 
LOGICAL           ,INTENT(IN)    :: LDVECADIN 
REAL(KIND=JPRB)                  :: PDLAT(KPROMB,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLA(KPROMB,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLO(KPROMB,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT5(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA5(KPROMB,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO5(KPROMB,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFUN5(KPROMB,KFLEV,12) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMB,KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KINC(KDIM*KFLEV+1,KPROMB) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZINC(KDIM*KFLEV+1,KPROMB) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PXSL(KPROMA*(KFLDX-KFLDN+1)) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXSL5(KPROMA*(KFLDX-KFLDN+1)) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXF(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXF5(KPROMB,KFLEV) 
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IB, ILEV, JJLEV, JLEV, JROF, IBASE

REAL(KIND=JPRB) :: Z115, Z125, Z215, Z225, ZCLA2, ZCLA25,&
 & ZCLA3, ZCLA35, ZCLA4, ZCLA45, ZDLAT5, ZDLO, &
 & ZDLO1, ZDLO15, ZDLO2, ZDLO25, ZDLO3, ZDLO35, &
 & ZDLO5, ZVALLO, ZVALLO1, ZVALLO15, ZVALLO2, &
 & ZVALLO25, ZVALLO3, ZVALLO35, ZVALLO5, &
 & ZFCLO215,ZFCLO315,ZFCLO415,ZFCLO225,ZFCLO325,ZFCLO425, &
 & ZFDCLO215,ZFDCLO315,ZFDCLO415,ZFDCLO225,ZFDCLO325,ZFDCLO425  

REAL(KIND=JPRB) :: ZSUM(KPROMB,12,KFLEV)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------

IF (LHOOK) CALL DR_HOOK('LAIDDITLAD',0,ZHOOK_HANDLE)
IBASE=(KFLD-1)*KPROMA
ILEV=1

IF( LSLADREP )THEN

  IF (.NOT.LDVECADIN) THEN

    DO JLEV=1,KFLEV

      DO JROF=KSTART,KPROF

!     Computation of coordinates and distances (trajectory).

        ZDLAT5 =PDLAT5(JROF,JLEV)
        ZCLA25 =PCLA5(JROF,JLEV,2)
        ZCLA35 =PCLA5(JROF,JLEV,3)
        ZCLA45 =PCLA5(JROF,JLEV,4)
  
        ZDLO5  =PDLO5(JROF,JLEV,0)
        ZDLO15 =PDLO5(JROF,JLEV,1)
        ZDLO25 =PDLO5(JROF,JLEV,2)
        ZDLO35 =PDLO5(JROF,JLEV,3)
  
        ZFCLO215=PFUN5(JROF,JLEV,1)          ! FCLO2(ZDLO15)
        ZFCLO315=PFUN5(JROF,JLEV,2)          ! FCLO3(ZDLO15)
        ZFCLO415=PFUN5(JROF,JLEV,3)          ! FCLO4(ZDLO15)
        ZFCLO225=PFUN5(JROF,JLEV,4)          ! FCLO2(ZDLO25)
        ZFCLO325=PFUN5(JROF,JLEV,5)          ! FCLO3(ZDLO25)
        ZFCLO425=PFUN5(JROF,JLEV,6)          ! FCLO4(ZDLO25)
        ZFDCLO215=PFUN5(JROF,JLEV,7)         ! FDCLO2(ZDLO15)
        ZFDCLO315=PFUN5(JROF,JLEV,8)         ! FDCLO3(ZDLO15)
        ZFDCLO415=PFUN5(JROF,JLEV,9)         ! FDCLO4(ZDLO15)
        ZFDCLO225=PFUN5(JROF,JLEV,10)        ! FDCLO2(ZDLO25)
        ZFDCLO325=PFUN5(JROF,JLEV,11)        ! FDCLO3(ZDLO25)
        ZFDCLO425=PFUN5(JROF,JLEV,12)        ! FDCLO4(ZDLO25)
  
        Z115=PXSL5(KL0(JROF,JLEV,1)+1)
        Z215=PXSL5(KL0(JROF,JLEV,1)+2)
        Z125=PXSL5(KL0(JROF,JLEV,2)+1)
        Z225=PXSL5(KL0(JROF,JLEV,2)+2)

!        interpolation (TRAJECTORY).

        ZVALLO5 =PXSL5(KL0(JROF,JLEV,0)+1) + ZDLO5 *&
         & ( PXSL5(KL0(JROF,JLEV,0)+2)-PXSL5(KL0(JROF,JLEV,0)+1) )  
        ZVALLO15=PXSL5(KL0(JROF,JLEV,1)  )&
         & +ZFCLO215*&
         & ( Z115-PXSL5(KL0(JROF,JLEV,1)  ) )&
         & +ZFCLO315*&
         & ( Z215-PXSL5(KL0(JROF,JLEV,1)  ) )&
         & +ZFCLO415*&
         & ( PXSL5(KL0(JROF,JLEV,1)+3)-PXSL5(KL0(JROF,JLEV,1)  ) )  
        ZVALLO25=PXSL5(KL0(JROF,JLEV,2)  )&
         & +ZFCLO225*&
         & ( Z125-PXSL5(KL0(JROF,JLEV,2)  ) )&
         & +ZFCLO325*&
         & ( Z225-PXSL5(KL0(JROF,JLEV,2)  ) )&
         & +ZFCLO425*&
         & ( PXSL5(KL0(JROF,JLEV,2)+3)-PXSL5(KL0(JROF,JLEV,2)  ) )  
        ZVALLO35=PXSL5(KL0(JROF,JLEV,3)+1) + ZDLO35*&
         & ( PXSL5(KL0(JROF,JLEV,3)+2)-PXSL5(KL0(JROF,JLEV,3)+1) )  

!         May not need this, but keep it for now:
        PXF5(JROF,JLEV)= ZVALLO5  + ZCLA25 * (ZVALLO15-ZVALLO5 )&
         & + ZCLA35 * (ZVALLO25-ZVALLO5 )&
         & + ZCLA45 * (ZVALLO35-ZVALLO5 )  

!        interpolation (adjoint).

        ZVALLO=(1.0_JPRB-ZCLA25-ZCLA35-ZCLA45)*PXF(JROF,JLEV)
        ZVALLO1=ZCLA25*PXF(JROF,JLEV)
        ZVALLO2=ZCLA35*PXF(JROF,JLEV)
        ZVALLO3=ZCLA45*PXF(JROF,JLEV)

        ZCLA2=(ZVALLO15-ZVALLO5)*PXF(JROF,JLEV)
        ZCLA3=(ZVALLO25-ZVALLO5)*PXF(JROF,JLEV)
        ZCLA4=(ZVALLO35-ZVALLO5)*PXF(JROF,JLEV)

        ZSUM(JROF,1,JLEV)=PSIGN(JROF,1,JLEV)*((1.0_JPRB-ZDLO5)*ZVALLO)
        ZSUM(JROF,2,JLEV)=PSIGN(JROF,2,JLEV)*(ZDLO5*ZVALLO)
        ZDLO=ZVALLO*( PXSL5(KL0(JROF,JLEV,0)+2)-PXSL5(KL0(JROF,JLEV,0)+1) )

        ZSUM(JROF,3,JLEV)=PSIGN(JROF,3,JLEV)* &
         & ((1.0_JPRB-ZFCLO215-ZFCLO315-ZFCLO415)*ZVALLO1)  
        ZSUM(JROF,4,JLEV)=PSIGN(JROF,4,JLEV)*(ZFCLO215*ZVALLO1)
        ZSUM(JROF,5,JLEV)=PSIGN(JROF,5,JLEV)*(ZFCLO315*ZVALLO1)
        ZSUM(JROF,6,JLEV)=PSIGN(JROF,6,JLEV)*(ZFCLO415*ZVALLO1)
        ZDLO1=((Z115-PXSL5(KL0(JROF,JLEV,1)))*ZFDCLO215&
         & +(Z215-PXSL5(KL0(JROF,JLEV,1)))*ZFDCLO315&
         & +(PXSL5(KL0(JROF,JLEV,1)+3)-PXSL5(KL0(JROF,JLEV,1)))&
         & *ZFDCLO415) * ZVALLO1  
  
        ZSUM(JROF,7,JLEV)=PSIGN(JROF,7,JLEV)* &
         & ((1.0_JPRB-ZFCLO225-ZFCLO325-ZFCLO425)*ZVALLO2)  
        ZSUM(JROF,8,JLEV)=PSIGN(JROF,8,JLEV)*(ZFCLO225*ZVALLO2)
        ZSUM(JROF,9,JLEV)=PSIGN(JROF,9,JLEV)*(ZFCLO325*ZVALLO2)
        ZSUM(JROF,10,JLEV)=PSIGN(JROF,10,JLEV)*(ZFCLO425*ZVALLO2)
        ZDLO2=((Z125-PXSL5(KL0(JROF,JLEV,2)))*ZFDCLO225&
         & +(Z225-PXSL5(KL0(JROF,JLEV,2)))*ZFDCLO325&
         & +(PXSL5(KL0(JROF,JLEV,2)+3)-PXSL5(KL0(JROF,JLEV,2)))&
         & *ZFDCLO425) * ZVALLO2  
    
        ZSUM(JROF,11,JLEV)=PSIGN(JROF,11,JLEV)*((1.0_JPRB-ZDLO35)*ZVALLO3)
        ZSUM(JROF,12,JLEV)=PSIGN(JROF,12,JLEV)*(ZDLO35*ZVALLO3)
        ZDLO3=ZVALLO3*( PXSL5(KL0(JROF,JLEV,3)+2)-PXSL5(KL0(JROF,JLEV,3)+1) )
  
        PCLA(JROF,JLEV,2)=PCLA(JROF,JLEV,2)+ZCLA2
        PCLA(JROF,JLEV,3)=PCLA(JROF,JLEV,3)+ZCLA3
        PCLA(JROF,JLEV,4)=PCLA(JROF,JLEV,4)+ZCLA4
  
        PDLO(JROF,JLEV,0)=PDLO(JROF,JLEV,0)+ZDLO
        PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,1)+ZDLO1
        PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,2)+ZDLO2
        PDLO(JROF,JLEV,3)=PDLO(JROF,JLEV,3)+ZDLO3
  
      ENDDO
    ENDDO

    DO JROF=KSTART,KPROF
      DO JLEV=1,KFLEV
        PXSL(KMAP(JROF,1,JLEV))=PXSL(KMAP(JROF,1,JLEV))+ZSUM(JROF,1,JLEV)
        PXSL(KMAP(JROF,2,JLEV))=PXSL(KMAP(JROF,2,JLEV))+ZSUM(JROF,2,JLEV)
        PXSL(KMAP(JROF,3,JLEV))=PXSL(KMAP(JROF,3,JLEV))+ZSUM(JROF,3,JLEV)
        PXSL(KMAP(JROF,4,JLEV))=PXSL(KMAP(JROF,4,JLEV))+ZSUM(JROF,4,JLEV)
        PXSL(KMAP(JROF,5,JLEV))=PXSL(KMAP(JROF,5,JLEV))+ZSUM(JROF,5,JLEV)
        PXSL(KMAP(JROF,6,JLEV))=PXSL(KMAP(JROF,6,JLEV))+ZSUM(JROF,6,JLEV)
        PXSL(KMAP(JROF,7,JLEV))=PXSL(KMAP(JROF,7,JLEV))+ZSUM(JROF,7,JLEV)
        PXSL(KMAP(JROF,8,JLEV))=PXSL(KMAP(JROF,8,JLEV))+ZSUM(JROF,8,JLEV)
        PXSL(KMAP(JROF,9,JLEV))=PXSL(KMAP(JROF,9,JLEV))+ZSUM(JROF,9,JLEV)
        PXSL(KMAP(JROF,10,JLEV))=PXSL(KMAP(JROF,10,JLEV))+ZSUM(JROF,10,JLEV)
        PXSL(KMAP(JROF,11,JLEV))=PXSL(KMAP(JROF,11,JLEV))+ZSUM(JROF,11,JLEV)
        PXSL(KMAP(JROF,12,JLEV))=PXSL(KMAP(JROF,12,JLEV))+ZSUM(JROF,12,JLEV)
      ENDDO
    ENDDO

  ELSE

    DO JJLEV=1,KSEP 
      DO JLEV=JJLEV,KFLEV,KSEP

        IB=(ILEV-1)*KDIM

!OCL NOVREC
        DO JROF=KSTART,KPROF

!     Computation of coordinates and distances (trajectory).

          ZDLAT5 =PDLAT5(JROF,JLEV)
          ZCLA25 =PCLA5(JROF,JLEV,2)
          ZCLA35 =PCLA5(JROF,JLEV,3)
          ZCLA45 =PCLA5(JROF,JLEV,4)
  
          ZDLO5  =PDLO5(JROF,JLEV,0)
          ZDLO15 =PDLO5(JROF,JLEV,1)
          ZDLO25 =PDLO5(JROF,JLEV,2)
          ZDLO35 =PDLO5(JROF,JLEV,3)
  
          ZFCLO215=PFUN5(JROF,JLEV,1)          ! FCLO2(ZDLO15)
          ZFCLO315=PFUN5(JROF,JLEV,2)          ! FCLO3(ZDLO15)
          ZFCLO415=PFUN5(JROF,JLEV,3)          ! FCLO4(ZDLO15)
          ZFCLO225=PFUN5(JROF,JLEV,4)          ! FCLO2(ZDLO25)
          ZFCLO325=PFUN5(JROF,JLEV,5)          ! FCLO3(ZDLO25)
          ZFCLO425=PFUN5(JROF,JLEV,6)          ! FCLO4(ZDLO25)
          ZFDCLO215=PFUN5(JROF,JLEV,7)         ! FDCLO2(ZDLO15)
          ZFDCLO315=PFUN5(JROF,JLEV,8)         ! FDCLO3(ZDLO15)
          ZFDCLO415=PFUN5(JROF,JLEV,9)         ! FDCLO4(ZDLO15)
          ZFDCLO225=PFUN5(JROF,JLEV,10)        ! FDCLO2(ZDLO25)
          ZFDCLO325=PFUN5(JROF,JLEV,11)        ! FDCLO3(ZDLO25)
          ZFDCLO425=PFUN5(JROF,JLEV,12)        ! FDCLO4(ZDLO25)
  
          Z115=PXSL5(KL0(JROF,JLEV,1)+1)
          Z215=PXSL5(KL0(JROF,JLEV,1)+2)
          Z125=PXSL5(KL0(JROF,JLEV,2)+1)
          Z225=PXSL5(KL0(JROF,JLEV,2)+2)

!        interpolation (TRAJECTORY).

          ZVALLO5 =PXSL5(KL0(JROF,JLEV,0)+1) + ZDLO5 *&
           & ( PXSL5(KL0(JROF,JLEV,0)+2)-PXSL5(KL0(JROF,JLEV,0)+1) )  
          ZVALLO15=PXSL5(KL0(JROF,JLEV,1)  )&
           & +ZFCLO215*&
           & ( Z115-PXSL5(KL0(JROF,JLEV,1)  ) )&
           & +ZFCLO315*&
           & ( Z215-PXSL5(KL0(JROF,JLEV,1)  ) )&
           & +ZFCLO415*&
           & ( PXSL5(KL0(JROF,JLEV,1)+3)-PXSL5(KL0(JROF,JLEV,1)  ) )  
          ZVALLO25=PXSL5(KL0(JROF,JLEV,2)  )&
           & +ZFCLO225*&
           & ( Z125-PXSL5(KL0(JROF,JLEV,2)  ) )&
           & +ZFCLO325*&
           & ( Z225-PXSL5(KL0(JROF,JLEV,2)  ) )&
           & +ZFCLO425*&
           & ( PXSL5(KL0(JROF,JLEV,2)+3)-PXSL5(KL0(JROF,JLEV,2)  ) )  
          ZVALLO35=PXSL5(KL0(JROF,JLEV,3)+1) + ZDLO35*&
           & ( PXSL5(KL0(JROF,JLEV,3)+2)-PXSL5(KL0(JROF,JLEV,3)+1) )  

!         May not need this, but keep it for now:
          PXF5(JROF,JLEV)= ZVALLO5  + ZCLA25 * (ZVALLO15-ZVALLO5 )&
           & + ZCLA35 * (ZVALLO25-ZVALLO5 )&
           & + ZCLA45 * (ZVALLO35-ZVALLO5 )  

!        interpolation (adjoint).

          KINC(IB+1,JROF)=IBASE+KMAP(JROF,1,JLEV)
          KINC(IB+2,JROF)=IBASE+KMAP(JROF,2,JLEV)
          KINC(IB+3,JROF)=IBASE+KMAP(JROF,3,JLEV)
          KINC(IB+4,JROF)=IBASE+KMAP(JROF,4,JLEV)
          KINC(IB+5,JROF)=IBASE+KMAP(JROF,5,JLEV)
          KINC(IB+6,JROF)=IBASE+KMAP(JROF,6,JLEV)
          KINC(IB+7,JROF)=IBASE+KMAP(JROF,7,JLEV)
          KINC(IB+8,JROF)=IBASE+KMAP(JROF,8,JLEV)
          KINC(IB+9,JROF)=IBASE+KMAP(JROF,9,JLEV)
          KINC(IB+10,JROF)=IBASE+KMAP(JROF,10,JLEV)
          KINC(IB+11,JROF)=IBASE+KMAP(JROF,11,JLEV)
          KINC(IB+12,JROF)=IBASE+KMAP(JROF,12,JLEV)
  
          ZVALLO=(1.0_JPRB-ZCLA25-ZCLA35-ZCLA45)*PXF(JROF,JLEV)
          ZVALLO1=ZCLA25*PXF(JROF,JLEV)
          ZVALLO2=ZCLA35*PXF(JROF,JLEV)
          ZVALLO3=ZCLA45*PXF(JROF,JLEV)

          ZCLA2=(ZVALLO15-ZVALLO5)*PXF(JROF,JLEV)
          ZCLA3=(ZVALLO25-ZVALLO5)*PXF(JROF,JLEV)
          ZCLA4=(ZVALLO35-ZVALLO5)*PXF(JROF,JLEV)

          PZINC(IB+1,JROF)=PSIGN(JROF,1,JLEV)*((1.0_JPRB-ZDLO5)*ZVALLO)
          PZINC(IB+2,JROF)=PSIGN(JROF,2,JLEV)*(ZDLO5*ZVALLO)
          ZDLO=ZVALLO*( PXSL5(KL0(JROF,JLEV,0)+2)-PXSL5(KL0(JROF,JLEV,0)+1) )

          PZINC(IB+3,JROF)=PSIGN(JROF,3,JLEV)&
           & *((1.0_JPRB-ZFCLO215-ZFCLO315-ZFCLO415)*ZVALLO1)  
          PZINC(IB+4,JROF)=PSIGN(JROF,4,JLEV)*(ZFCLO215*ZVALLO1)
          PZINC(IB+5,JROF)=PSIGN(JROF,5,JLEV)*(ZFCLO315*ZVALLO1)
          PZINC(IB+6,JROF)=PSIGN(JROF,6,JLEV)*(ZFCLO415*ZVALLO1)
          ZDLO1=((Z115-PXSL5(KL0(JROF,JLEV,1)))*ZFDCLO215&
           & +(Z215-PXSL5(KL0(JROF,JLEV,1)))*ZFDCLO315&
           & +(PXSL5(KL0(JROF,JLEV,1)+3)-PXSL5(KL0(JROF,JLEV,1)))&
           & *ZFDCLO415) * ZVALLO1  
  
          PZINC(IB+7,JROF)=PSIGN(JROF,7,JLEV)&
           & *((1.0_JPRB-ZFCLO225-ZFCLO325-ZFCLO425)*ZVALLO2)  
          PZINC(IB+8,JROF)=PSIGN(JROF,8,JLEV)*(ZFCLO225*ZVALLO2)
          PZINC(IB+9,JROF)=PSIGN(JROF,9,JLEV)*(ZFCLO325*ZVALLO2)
          PZINC(IB+10,JROF)=PSIGN(JROF,10,JLEV)*(ZFCLO425*ZVALLO2)
          ZDLO2=((Z125-PXSL5(KL0(JROF,JLEV,2)))*ZFDCLO225&
           & +(Z225-PXSL5(KL0(JROF,JLEV,2)))*ZFDCLO325&
           & +(PXSL5(KL0(JROF,JLEV,2)+3)-PXSL5(KL0(JROF,JLEV,2)))&
           & *ZFDCLO425) * ZVALLO2  
  
          PZINC(IB+11,JROF)=PSIGN(JROF,11,JLEV)*((1.0_JPRB-ZDLO35)*ZVALLO3)
          PZINC(IB+12,JROF)=PSIGN(JROF,12,JLEV)*(ZDLO35*ZVALLO3)
          ZDLO3=ZVALLO3*( PXSL5(KL0(JROF,JLEV,3)+2)-PXSL5(KL0(JROF,JLEV,3)+1) )
  
          PCLA(JROF,JLEV,2)=PCLA(JROF,JLEV,2)+ZCLA2
          PCLA(JROF,JLEV,3)=PCLA(JROF,JLEV,3)+ZCLA3
          PCLA(JROF,JLEV,4)=PCLA(JROF,JLEV,4)+ZCLA4
  
          PDLO(JROF,JLEV,0)=PDLO(JROF,JLEV,0)+ZDLO
          PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,1)+ZDLO1
          PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,2)+ZDLO2
          PDLO(JROF,JLEV,3)=PDLO(JROF,JLEV,3)+ZDLO3
  
        ENDDO
        ILEV=ILEV+1
      ENDDO
    ENDDO

  ENDIF

ELSE         !(non-reproducible)

  IF (.NOT.LDVECADIN) THEN

    DO JLEV=1,KFLEV

      DO JROF=KSTART,KPROF

!     Computation of coordinates and distances (trajectory).

        ZDLAT5 =PDLAT5(JROF,JLEV)
        ZCLA25 =PCLA5(JROF,JLEV,2)
        ZCLA35 =PCLA5(JROF,JLEV,3)
        ZCLA45 =PCLA5(JROF,JLEV,4)
  
        ZDLO5  =PDLO5(JROF,JLEV,0)
        ZDLO15 =PDLO5(JROF,JLEV,1)
        ZDLO25 =PDLO5(JROF,JLEV,2)
        ZDLO35 =PDLO5(JROF,JLEV,3)

        ZFCLO215=PFUN5(JROF,JLEV,1)          ! FCLO2(ZDLO15)
        ZFCLO315=PFUN5(JROF,JLEV,2)          ! FCLO3(ZDLO15)
        ZFCLO415=PFUN5(JROF,JLEV,3)          ! FCLO4(ZDLO15)
        ZFCLO225=PFUN5(JROF,JLEV,4)          ! FCLO2(ZDLO25)
        ZFCLO325=PFUN5(JROF,JLEV,5)          ! FCLO3(ZDLO25)
        ZFCLO425=PFUN5(JROF,JLEV,6)          ! FCLO4(ZDLO25)
        ZFDCLO215=PFUN5(JROF,JLEV,7)         ! FDCLO2(ZDLO15)
        ZFDCLO315=PFUN5(JROF,JLEV,8)         ! FDCLO3(ZDLO15)
        ZFDCLO415=PFUN5(JROF,JLEV,9)         ! FDCLO4(ZDLO15)
        ZFDCLO225=PFUN5(JROF,JLEV,10)        ! FDCLO2(ZDLO25)
        ZFDCLO325=PFUN5(JROF,JLEV,11)        ! FDCLO3(ZDLO25)
        ZFDCLO425=PFUN5(JROF,JLEV,12)        ! FDCLO4(ZDLO25)
  
        Z115=PXSL5(KL0(JROF,JLEV,1)+1)
        Z215=PXSL5(KL0(JROF,JLEV,1)+2)
        Z125=PXSL5(KL0(JROF,JLEV,2)+1)
        Z225=PXSL5(KL0(JROF,JLEV,2)+2)

!        interpolation (TRAJECTORY).

        ZVALLO5 =PXSL5(KL0(JROF,JLEV,0)+1) + ZDLO5 *&
         & ( PXSL5(KL0(JROF,JLEV,0)+2)-PXSL5(KL0(JROF,JLEV,0)+1) )  
        ZVALLO15=PXSL5(KL0(JROF,JLEV,1)  )&
         & +ZFCLO215*&
         & ( Z115-PXSL5(KL0(JROF,JLEV,1)  ) )&
         & +ZFCLO315*&
         & ( Z215-PXSL5(KL0(JROF,JLEV,1)  ) )&
         & +ZFCLO415*&
         & ( PXSL5(KL0(JROF,JLEV,1)+3)-PXSL5(KL0(JROF,JLEV,1)  ) )  
        ZVALLO25=PXSL5(KL0(JROF,JLEV,2)  )&
         & +ZFCLO225*&
         & ( Z125-PXSL5(KL0(JROF,JLEV,2)  ) )&
         & +ZFCLO325*&
         & ( Z225-PXSL5(KL0(JROF,JLEV,2)  ) )&
         & +ZFCLO425*&
         & ( PXSL5(KL0(JROF,JLEV,2)+3)-PXSL5(KL0(JROF,JLEV,2)  ) )  
        ZVALLO35=PXSL5(KL0(JROF,JLEV,3)+1) + ZDLO35*&
         & ( PXSL5(KL0(JROF,JLEV,3)+2)-PXSL5(KL0(JROF,JLEV,3)+1) )  

!         May not need this, but keep it for now:
        PXF5(JROF,JLEV)= ZVALLO5  + ZCLA25 * (ZVALLO15-ZVALLO5 )&
         & + ZCLA35 * (ZVALLO25-ZVALLO5 )&
         & + ZCLA45 * (ZVALLO35-ZVALLO5 )  

!        interpolation (adjoint).

        ZVALLO=(1.0_JPRB-ZCLA25-ZCLA35-ZCLA45)*PXF(JROF,JLEV)
        ZVALLO1=ZCLA25*PXF(JROF,JLEV)
        ZVALLO2=ZCLA35*PXF(JROF,JLEV)
        ZVALLO3=ZCLA45*PXF(JROF,JLEV)

        ZCLA2=(ZVALLO15-ZVALLO5)*PXF(JROF,JLEV)
        ZCLA3=(ZVALLO25-ZVALLO5)*PXF(JROF,JLEV)
        ZCLA4=(ZVALLO35-ZVALLO5)*PXF(JROF,JLEV)
  
        PXSL(KL0(JROF,JLEV,0)+1)=PXSL(KL0(JROF,JLEV,0)+1)&
         & +(1.0_JPRB-ZDLO5)*ZVALLO  
        PXSL(KL0(JROF,JLEV,0)+2)=PXSL(KL0(JROF,JLEV,0)+2)&
         & +ZDLO5*ZVALLO  
        ZDLO=ZVALLO*( PXSL5(KL0(JROF,JLEV,0)+2)-PXSL5(KL0(JROF,JLEV,0)+1) )
  
        PXSL(KL0(JROF,JLEV,1))=PXSL(KL0(JROF,JLEV,1))&
         & +(1.0_JPRB-ZFCLO215-ZFCLO315-ZFCLO415)*ZVALLO1  
        PXSL(KL0(JROF,JLEV,1)+1)=PXSL(KL0(JROF,JLEV,1)+1)&
         & +ZFCLO215*ZVALLO1  
        PXSL(KL0(JROF,JLEV,1)+2)=PXSL(KL0(JROF,JLEV,1)+2)&
         & +ZFCLO315*ZVALLO1  
        PXSL(KL0(JROF,JLEV,1)+3)=PXSL(KL0(JROF,JLEV,1)+3)&
         & +ZFCLO415*ZVALLO1  
        ZDLO1=((Z115-PXSL5(KL0(JROF,JLEV,1)))*ZFDCLO215&
         & +(Z215-PXSL5(KL0(JROF,JLEV,1)))*ZFDCLO315&
         & +(PXSL5(KL0(JROF,JLEV,1)+3)-PXSL5(KL0(JROF,JLEV,1)))&
         & *ZFDCLO415) * ZVALLO1  
  
        PXSL(KL0(JROF,JLEV,2))=PXSL(KL0(JROF,JLEV,2))&
         & +(1.0_JPRB-ZFCLO225-ZFCLO325-ZFCLO425)*ZVALLO2  
        PXSL(KL0(JROF,JLEV,2)+1)=PXSL(KL0(JROF,JLEV,2)+1)&
         & +ZFCLO225*ZVALLO2  
        PXSL(KL0(JROF,JLEV,2)+2)=PXSL(KL0(JROF,JLEV,2)+2)&
         & +ZFCLO325*ZVALLO2  
        PXSL(KL0(JROF,JLEV,2)+3)=PXSL(KL0(JROF,JLEV,2)+3)&
         & +ZFCLO425*ZVALLO2  
        ZDLO2=((Z125-PXSL5(KL0(JROF,JLEV,2)))*ZFDCLO225&
         & +(Z225-PXSL5(KL0(JROF,JLEV,2)))*ZFDCLO325&
         & +(PXSL5(KL0(JROF,JLEV,2)+3)-PXSL5(KL0(JROF,JLEV,2)))&
         & *ZFDCLO425) * ZVALLO2  
  
        PXSL(KL0(JROF,JLEV,3)+1)=PXSL(KL0(JROF,JLEV,3)+1)&
         & +(1.0_JPRB-ZDLO35)*ZVALLO3  
        PXSL(KL0(JROF,JLEV,3)+2)=PXSL(KL0(JROF,JLEV,3)+2)&
         & +ZDLO35*ZVALLO3  
        ZDLO3=ZVALLO3*( PXSL5(KL0(JROF,JLEV,3)+2)-PXSL5(KL0(JROF,JLEV,3)+1) )
  
        PCLA(JROF,JLEV,2)=PCLA(JROF,JLEV,2)+ZCLA2
        PCLA(JROF,JLEV,3)=PCLA(JROF,JLEV,3)+ZCLA3
        PCLA(JROF,JLEV,4)=PCLA(JROF,JLEV,4)+ZCLA4
  
        PDLO(JROF,JLEV,0)=PDLO(JROF,JLEV,0)+ZDLO
        PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,1)+ZDLO1
        PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,2)+ZDLO2
        PDLO(JROF,JLEV,3)=PDLO(JROF,JLEV,3)+ZDLO3
  
      ENDDO
    ENDDO

  ELSE

    DO JJLEV=1,KSEP 
      DO JLEV=JJLEV,KFLEV,KSEP

        IB=(ILEV-1)*KDIM

!OCL NOVREC
        DO JROF=KSTART,KPROF

!     Computation of coordinates and distances (trajectory).

          ZDLAT5 =PDLAT5(JROF,JLEV)
          ZCLA25 =PCLA5(JROF,JLEV,2)
          ZCLA35 =PCLA5(JROF,JLEV,3)
          ZCLA45 =PCLA5(JROF,JLEV,4)
  
          ZDLO5  =PDLO5(JROF,JLEV,0)
          ZDLO15 =PDLO5(JROF,JLEV,1)
          ZDLO25 =PDLO5(JROF,JLEV,2)
          ZDLO35 =PDLO5(JROF,JLEV,3)

          ZFCLO215=PFUN5(JROF,JLEV,1)          ! FCLO2(ZDLO15)
          ZFCLO315=PFUN5(JROF,JLEV,2)          ! FCLO3(ZDLO15)
          ZFCLO415=PFUN5(JROF,JLEV,3)          ! FCLO4(ZDLO15)
          ZFCLO225=PFUN5(JROF,JLEV,4)          ! FCLO2(ZDLO25)
          ZFCLO325=PFUN5(JROF,JLEV,5)          ! FCLO3(ZDLO25)
          ZFCLO425=PFUN5(JROF,JLEV,6)          ! FCLO4(ZDLO25)
          ZFDCLO215=PFUN5(JROF,JLEV,7)         ! FDCLO2(ZDLO15)
          ZFDCLO315=PFUN5(JROF,JLEV,8)         ! FDCLO3(ZDLO15)
          ZFDCLO415=PFUN5(JROF,JLEV,9)         ! FDCLO4(ZDLO15)
          ZFDCLO225=PFUN5(JROF,JLEV,10)        ! FDCLO2(ZDLO25)
          ZFDCLO325=PFUN5(JROF,JLEV,11)        ! FDCLO3(ZDLO25)
          ZFDCLO425=PFUN5(JROF,JLEV,12)        ! FDCLO4(ZDLO25)
  
          Z115=PXSL5(KL0(JROF,JLEV,1)+1)
          Z215=PXSL5(KL0(JROF,JLEV,1)+2)
          Z125=PXSL5(KL0(JROF,JLEV,2)+1)
          Z225=PXSL5(KL0(JROF,JLEV,2)+2)

!        interpolation (TRAJECTORY).

          ZVALLO5 =PXSL5(KL0(JROF,JLEV,0)+1) + ZDLO5 *&
           & ( PXSL5(KL0(JROF,JLEV,0)+2)-PXSL5(KL0(JROF,JLEV,0)+1) )  
          ZVALLO15=PXSL5(KL0(JROF,JLEV,1)  )&
           & +ZFCLO215*&
           & ( Z115-PXSL5(KL0(JROF,JLEV,1)  ) )&
           & +ZFCLO315*&
           & ( Z215-PXSL5(KL0(JROF,JLEV,1)  ) )&
           & +ZFCLO415*&
           & ( PXSL5(KL0(JROF,JLEV,1)+3)-PXSL5(KL0(JROF,JLEV,1)  ) )  
          ZVALLO25=PXSL5(KL0(JROF,JLEV,2)  )&
           & +ZFCLO225*&
           & ( Z125-PXSL5(KL0(JROF,JLEV,2)  ) )&
           & +ZFCLO325*&
           & ( Z225-PXSL5(KL0(JROF,JLEV,2)  ) )&
           & +ZFCLO425*&
           & ( PXSL5(KL0(JROF,JLEV,2)+3)-PXSL5(KL0(JROF,JLEV,2)  ) )  
          ZVALLO35=PXSL5(KL0(JROF,JLEV,3)+1) + ZDLO35*&
           & ( PXSL5(KL0(JROF,JLEV,3)+2)-PXSL5(KL0(JROF,JLEV,3)+1) )  

!         May not need this, but keep it for now:
          PXF5(JROF,JLEV)= ZVALLO5  + ZCLA25 * (ZVALLO15-ZVALLO5 )&
           & + ZCLA35 * (ZVALLO25-ZVALLO5 )&
           & + ZCLA45 * (ZVALLO35-ZVALLO5 )  

!        interpolation (adjoint).

          KINC(IB+1,JROF)=IBASE+KL0(JROF,JLEV,0)+1
          KINC(IB+2,JROF)=IBASE+KL0(JROF,JLEV,0)+2
          KINC(IB+3,JROF)=IBASE+KL0(JROF,JLEV,1)
          KINC(IB+4,JROF)=IBASE+KL0(JROF,JLEV,1)+1
          KINC(IB+5,JROF)=IBASE+KL0(JROF,JLEV,1)+2
          KINC(IB+6,JROF)=IBASE+KL0(JROF,JLEV,1)+3
          KINC(IB+7,JROF)=IBASE+KL0(JROF,JLEV,2)
          KINC(IB+8,JROF)=IBASE+KL0(JROF,JLEV,2)+1
          KINC(IB+9,JROF)=IBASE+KL0(JROF,JLEV,2)+2
          KINC(IB+10,JROF)=IBASE+KL0(JROF,JLEV,2)+3
          KINC(IB+11,JROF)=IBASE+KL0(JROF,JLEV,3)+1
          KINC(IB+12,JROF)=IBASE+KL0(JROF,JLEV,3)+2

          ZVALLO=(1.0_JPRB-ZCLA25-ZCLA35-ZCLA45)*PXF(JROF,JLEV)
          ZVALLO1=ZCLA25*PXF(JROF,JLEV)
          ZVALLO2=ZCLA35*PXF(JROF,JLEV)
          ZVALLO3=ZCLA45*PXF(JROF,JLEV)

          ZCLA2=(ZVALLO15-ZVALLO5)*PXF(JROF,JLEV)
          ZCLA3=(ZVALLO25-ZVALLO5)*PXF(JROF,JLEV)
          ZCLA4=(ZVALLO35-ZVALLO5)*PXF(JROF,JLEV)
  
          PZINC(IB+1,JROF)=(1.0_JPRB-ZDLO5)*ZVALLO
          PZINC(IB+2,JROF)=ZDLO5*ZVALLO
          ZDLO=ZVALLO*( PXSL5(KL0(JROF,JLEV,0)+2)-PXSL5(KL0(JROF,JLEV,0)+1) )
  
          PZINC(IB+3,JROF)=&
           & (1.0_JPRB-ZFCLO215-ZFCLO315-ZFCLO415)*ZVALLO1  
          PZINC(IB+4,JROF)= ZFCLO215*ZVALLO1
          PZINC(IB+5,JROF)= ZFCLO315*ZVALLO1
          PZINC(IB+6,JROF)= ZFCLO415*ZVALLO1
          ZDLO1=((Z115-PXSL5(KL0(JROF,JLEV,1)))*ZFDCLO215&
           & +(Z215-PXSL5(KL0(JROF,JLEV,1)))*ZFDCLO315&
           & +(PXSL5(KL0(JROF,JLEV,1)+3)-PXSL5(KL0(JROF,JLEV,1)))&
           & *ZFDCLO415) * ZVALLO1  
  
          PZINC(IB+7,JROF)=&
           & (1.0_JPRB-ZFCLO225-ZFCLO325-ZFCLO425)*ZVALLO2  
          PZINC(IB+8,JROF)=ZFCLO225*ZVALLO2
          PZINC(IB+9,JROF)=ZFCLO325*ZVALLO2
          PZINC(IB+10,JROF)=ZFCLO425*ZVALLO2
          ZDLO2=((Z125-PXSL5(KL0(JROF,JLEV,2)))*ZFDCLO225&
           & +(Z225-PXSL5(KL0(JROF,JLEV,2)))*ZFDCLO325&
           & +(PXSL5(KL0(JROF,JLEV,2)+3)-PXSL5(KL0(JROF,JLEV,2)))&
           & *ZFDCLO425) * ZVALLO2  
  
          PZINC(IB+11,JROF)=(1.0_JPRB-ZDLO35)*ZVALLO3
          PZINC(IB+12,JROF)=ZDLO35*ZVALLO3
          ZDLO3=ZVALLO3*( PXSL5(KL0(JROF,JLEV,3)+2)-PXSL5(KL0(JROF,JLEV,3)+1) )
  
          PCLA(JROF,JLEV,2)=PCLA(JROF,JLEV,2)+ZCLA2
          PCLA(JROF,JLEV,3)=PCLA(JROF,JLEV,3)+ZCLA3
          PCLA(JROF,JLEV,4)=PCLA(JROF,JLEV,4)+ZCLA4
  
          PDLO(JROF,JLEV,0)=PDLO(JROF,JLEV,0)+ZDLO
          PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,1)+ZDLO1
          PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,2)+ZDLO2
          PDLO(JROF,JLEV,3)=PDLO(JROF,JLEV,3)+ZDLO3
  
        ENDDO
        ILEV=ILEV+1
      ENDDO
    ENDDO

  ENDIF

ENDIF

IF (LHOOK) CALL DR_HOOK('LAIDDITLAD',1,ZHOOK_HANDLE)
END SUBROUTINE LAIDDITLAD
