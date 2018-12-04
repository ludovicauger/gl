      subroutine FldAlgnByLevel(ctype)

      use mod_kons, only : jprb, jpim, missing
      use mod_luio, only : nout 
      use mod_domain, only : nlevmod
      use mod_radar, only :  idim, jdim, kdim, kmn, &
                             & OBSDOWSCAN, MODDOWSCAN, OBSREFSCAN, MODREFSCAN, THREF, MODDOWSCANinit, MODREFSCANinit
      use mod_radarobop, only : Hlevlist
      use mod_fldalgn
      use mod_flds, only : VR, PUF5, PVF5
      use mod_flds, only : REF, PTF5, PQF5, PRH, PCLWF5, PCIWF5, PSWF5, PRWF5,PGWF5 
      use mod_mpi, only : myproc
 
      implicit none

      character(len=3), intent(in) :: ctype

      logical :: llflag
      integer :: iter, klev, iok
      integer :: luo, luorec, isc, k, kk
!
!
! Prepare the LPF, transition band from 20. Km to 10 Km
!
      CALL DefLPF(20.0_jprb,10.0_jprb)

! from 40 Km to 20 : CALL DefLPF(40.0_jprb,20.0_jprb)

      CALL initialize_algnfields(2*idim,2*jdim,ctype) 

      write(nout(myproc),'(A,I3.3)') 'FldAlgnByLevel: proc=',myproc,' MaxNumberIterations=',maxiters(1)
!
!!
!
      select case(ctype)

      case ('WND')

      iter=0
      CALL mydopplsim2(0)

      MODDOWSCANinit=MODDOWSCAN
        
      case ('REF')
      
      iter=0
      CALL myreflectsimX

      MODREFSCANinit=MODREFSCAN

      case default
      write(*,*) 'FldAlgnByLevel proc= ',myproc,' case '//ctype//' wrong'
      CALL abort 

      end select
!
!!
!
      ONITERS : do iter=1,maxval(maxiters)

         ONLEVELS : do klev=1,kdim

            if ( .not. Hlevlist(klev) ) cycle ONLEVELS 

            CALL SourceTermByLevel(ctype,iter,klev)

            CALL SolveALgnEq_gsl(ctype,iter,klev)

            CALL DisplaceProxy2(ctype,iter,klev) 

            iok=0
            CALL CheckConvergenceByLevel(ctype,iter,klev,iok)
            if ( iok > 0 ) then
            Hlevlist(klev)=.FALSE. 
            endif

            if ( ctype(1:3) == 'REF' .and. Hlevlist(klev) ) CALL DragOtherFields(iter,klev)

         enddo ONLEVELS 

      select case (ctype)

      case ('WND')
      CALL mydopplsim2(0)

      case ('REF')

      CALL myreflectsimX

      end select

      iok=0
      CALL CheckConvergence2(ctype,iter,iok)
      if (iok>0) exit ONITERS 

      if ( .not. any(Hlevlist) ) then
      write(nout(myproc),'(A)') 'FldAlgnByLevel: proc=',myproc,' WARNING No levels left for alignment!'
      exit ONITERS
      endif

      enddo ONITERS 

! Evaluate FA results

      CALL EvaluateFA(ctype)

      end subroutine FldAlgnByLevel
