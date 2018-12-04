        subroutine ReceiveSPFields

        use mod_kons,  only : jpim
        use mod_nml, only : verboselev
        use mod_domain, only : nlevmod, GMVSPVOR, GMVSPDIV, GMVSPT, GMVSPVD, GMVSPVD2, GMVSPPD, GMVSPPD2, GMVSPPS
        use mod_domain, only : GMVSP_W, GMVSP_FI, GMVSP_SHD, GMVSP_GWRHS
        use mod_flds, only : iptsparr, SPVOR, SPDIV, SP_W, SP_FI, SP_SHD, SPVD, SPVD2, SPT, SPPD, SPPD2, SPPS, SP_GWRHS

        use mod_mpi
        use mod_luio, only : nout 

        implicit none

        integer(kind=jpim) :: ic, jtsk, count, tag, ierror, isp1, isp2, spdim
        real(kind=jprb) :: xx(nlevmod)
        logical :: lprint=.FALSE.

        ierror=0
        if ( verboselev > 0 ) lprint=.TRUE.


        SELECT CASE (mytask)

        CASE ( 0 )

        nrecvspcks=0

        RECVMPI : do jtsk=0,ntasks-1

        isp1=iptsparr(jtsk+1,1)
        isp2=iptsparr(jtsk+1,2)
        spdim=iptsparr(jtsk+1,3)

        if ( jtsk == mytask ) then

        GMVSPVOR(1:nlevmod,isp1:isp2) = SPVOR(1:nlevmod,1:spdim)
        GMVSPDIV(1:nlevmod,isp1:isp2) = SPDIV(1:nlevmod,1:spdim)
        GMVSP_W(1:nlevmod,isp1:isp2)  = SP_W(1:nlevmod,1:spdim) 
        GMVSPT(1:nlevmod,isp1:isp2)   = SPT(1:nlevmod,1:spdim)
        GMVSPPS(isp1:isp2)            = SPPS(1:spdim)

        GMVSPVD(1:nlevmod,isp1:isp2)   = SPVD(1:nlevmod,1:spdim)
        GMVSPVD2(1:nlevmod,isp1:isp2)  = SPVD2(1:nlevmod,1:spdim)

        GMVSPPD(1:nlevmod,isp1:isp2)   = SPPD(1:nlevmod,1:spdim)
        GMVSPPD2(1:nlevmod,isp1:isp2)  = SPPD2(1:nlevmod,1:spdim)

        GMVSP_FI(1:nlevmod,isp1:isp2)  = SP_FI(1:nlevmod,1:spdim)
        GMVSP_SHD(1:nlevmod,isp1:isp2) = SP_SHD(1:nlevmod,1:spdim)        

        GMVSP_GWRHS(1:nlevmod,isp1:isp2) = SP_GWRHS(1:nlevmod,1:spdim)

        cycle RECVMPI

        endif

        nrecvspcks=nrecvspcks+1

        tag=2000+jtsk
        count=spdim*nlevmod
        call MPI_RECV(GMVSPVOR(1:nlevmod,isp1:isp2),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,mpistatus,ierror)

        tag=2050+jtsk
        count=spdim*nlevmod
        call MPI_RECV(GMVSPDIV(1:nlevmod,isp1:isp2),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,mpistatus,ierror)

        tag=2100+jtsk
        count=spdim*nlevmod
        call MPI_RECV(GMVSP_W(1:nlevmod,isp1:isp2),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,mpistatus,ierror)

        tag=2150+jtsk
        count=spdim*nlevmod
        call MPI_RECV(GMVSPVD(1:nlevmod,isp1:isp2),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,mpistatus,ierror)

        tag=2151+jtsk
        count=spdim*nlevmod
        call MPI_RECV(GMVSPVD2(1:nlevmod,isp1:isp2),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,mpistatus,ierror)

        tag=2200+jtsk
        count=spdim*nlevmod
        call MPI_RECV(GMVSPT(1:nlevmod,isp1:isp2),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,mpistatus,ierror)

        tag=2250+jtsk
        count=spdim*nlevmod
        call MPI_RECV(GMVSPPD(1:nlevmod,isp1:isp2),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,mpistatus,ierror)

        tag=2300+jtsk
        count=spdim
        call MPI_RECV(GMVSPPS(isp1:isp2),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,mpistatus,ierror)

        tag=2350+jtsk
        count=spdim*nlevmod
        call MPI_RECV(GMVSP_FI(1:nlevmod,isp1:isp2),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,mpistatus,ierror)

        tag=2400+jtsk
        count=spdim*nlevmod
        call MPI_RECV(GMVSP_SHD(1:nlevmod,isp1:isp2),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,mpistatus,ierror)

        tag=2450+jtsk
        count=spdim*nlevmod
        call MPI_RECV(GMVSP_GWRHS(1:nlevmod,isp1:isp2),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,mpistatus,ierror)

        tag=2500+jtsk
        count=spdim*nlevmod
        call MPI_RECV(GMVSPPD2(1:nlevmod,isp1:isp2),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,mpistatus,ierror)


        if ( lprint ) then

        write(nout(myproc),*) 'GMVSPVOR @task 0 from task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVSPVOR(1:nlevmod,isp1:isp2)),' maxloc ',maxloc(GMVSPVOR(1:nlevmod,isp1:isp2))
        write(nout(myproc),*) ' min=',minval(GMVSPVOR(1:nlevmod,isp1:isp2)),' minloc ',minloc(GMVSPVOR(1:nlevmod,isp1:isp2))
        write(nout(myproc),*) ' sum=',sum(GMVSPVOR(1:nlevmod,isp1:isp2))

        write(nout(myproc),*) 'GMVSPDIV @task 0 from task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVSPDIV(1:nlevmod,isp1:isp2)),' maxloc ',maxloc(GMVSPDIV(1:nlevmod,isp1:isp2))
        write(nout(myproc),*) ' min=',minval(GMVSPDIV(1:nlevmod,isp1:isp2)),' minloc ',minloc(GMVSPDIV(1:nlevmod,isp1:isp2))
        write(nout(myproc),*) ' sum=',sum(GMVSPDIV(1:nlevmod,isp1:isp2))

        write(nout(myproc),*) 'GMVSP_W @task 0 from task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVSP_W(1:nlevmod,isp1:isp2)),' maxloc ',maxloc(GMVSP_W(1:nlevmod,isp1:isp2))
        write(nout(myproc),*) ' min=',minval(GMVSP_W(1:nlevmod,isp1:isp2)),' minloc ',minloc(GMVSP_W(1:nlevmod,isp1:isp2))
        write(nout(myproc),*) ' sum=',sum(GMVSP_W(1:nlevmod,isp1:isp2))

        write(nout(myproc),*) 'GMVSPVD @task 0 from task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVSPVD(1:nlevmod,isp1:isp2)),' maxloc ',maxloc(GMVSPVD(1:nlevmod,isp1:isp2))
        write(nout(myproc),*) ' min=',minval(GMVSPVD(1:nlevmod,isp1:isp2)),' minloc ',minloc(GMVSPVD(1:nlevmod,isp1:isp2))
        write(nout(myproc),*) ' sum=',sum(GMVSPVD(1:nlevmod,isp1:isp2))

        write(nout(myproc),*) 'GMVSPVD2 @task 0 from task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVSPVD2(1:nlevmod,isp1:isp2)),' maxloc ',maxloc(GMVSPVD2(1:nlevmod,isp1:isp2))
        write(nout(myproc),*) ' min=',minval(GMVSPVD2(1:nlevmod,isp1:isp2)),' minloc ',minloc(GMVSPVD2(1:nlevmod,isp1:isp2))
        write(nout(myproc),*) ' sum=',sum(GMVSPVD2(1:nlevmod,isp1:isp2))

        write(nout(myproc),*) 'GMVSPT @task 0 from task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVSPT(1:nlevmod,isp1:isp2)),' maxloc ',maxloc(GMVSPT(1:nlevmod,isp1:isp2))
        write(nout(myproc),*) ' min=',minval(GMVSPT(1:nlevmod,isp1:isp2)),' minloc ',minloc(GMVSPT(1:nlevmod,isp1:isp2))
        write(nout(myproc),*) ' sum=',sum(GMVSPT(1:nlevmod,isp1:isp2))

        write(nout(myproc),*) 'GMVSPPD @task 0 from task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVSPPD(1:nlevmod,isp1:isp2)),' maxloc ',maxloc(GMVSPPD(1:nlevmod,isp1:isp2))
        write(nout(myproc),*) ' min=',minval(GMVSPPD(1:nlevmod,isp1:isp2)),' minloc ',minloc(GMVSPPD(1:nlevmod,isp1:isp2))
        write(nout(myproc),*) ' sum=',sum(GMVSPPD(1:nlevmod,isp1:isp2))

        write(nout(myproc),*) 'GMVSPPS @task 0 from task ',jtsk
        write(nout(myproc),*) ' max=',maxval(GMVSPPS(isp1:isp2)),' maxloc ',maxloc(GMVSPPS(isp1:isp2))
        write(nout(myproc),*) ' min=',minval(GMVSPPS(isp1:isp2)),' minloc ',minloc(GMVSPPS(isp1:isp2))
        write(nout(myproc),*) ' sum=',sum(GMVSPPS(isp1:isp2))

        endif 

        enddo RECVMPI

!!!!!!!!!

        CASE ( 1: )

        spdim=iptsparr(mytask+1,3)

        tag=1000+mytask
        count=spdim*nlevmod
        call MPI_RECV(SPVOR(1:nlevmod,1:spdim),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,mpistatus,ierror)

        tag=1050+mytask
        count=spdim*nlevmod
        call MPI_RECV(SPDIV(1:nlevmod,1:spdim),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,mpistatus,ierror)

        tag=1100+mytask
        count=spdim*nlevmod
        call MPI_RECV(SP_W(1:nlevmod,1:spdim),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,mpistatus,ierror)

        tag=1150+mytask
        count=spdim*nlevmod
        call MPI_RECV(SPT(1:nlevmod,1:spdim),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,mpistatus,ierror)

        tag=1200+mytask
        count=spdim
        call MPI_RECV(SPPS(1:spdim),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,mpistatus,ierror)

        if ( lprint ) then

        write(nout(myproc),*) 'SPVOR @task ',mytask,' from task  0'
        write(nout(myproc),*) ' max=',maxval(SPVOR(1:nlevmod,1:spdim)),' maxloc ',maxloc(SPVOR(1:nlevmod,1:spdim))
        write(nout(myproc),*) ' min=',minval(SPVOR(1:nlevmod,1:spdim)),' minloc ',minloc(SPVOR(1:nlevmod,1:spdim))
        write(nout(myproc),*) ' sum=',sum(SPVOR(1:nlevmod,1:spdim))

        write(nout(myproc),*) 'SPDIV @task ',mytask,' from task  0'
        write(nout(myproc),*) ' max=',maxval(SPDIV(1:nlevmod,1:spdim)),' maxloc ',maxloc(SPDIV(1:nlevmod,1:spdim))
        write(nout(myproc),*) ' min=',minval(SPDIV(1:nlevmod,1:spdim)),' minloc ',minloc(SPDIV(1:nlevmod,1:spdim))
        write(nout(myproc),*) ' sum=',sum(SPDIV(1:nlevmod,1:spdim))

        write(nout(myproc),*) 'SP_W @task ',mytask,' from task  0'
        write(nout(myproc),*) ' max=',maxval(SP_W(1:nlevmod,1:spdim)),' maxloc ',maxloc(SP_W(1:nlevmod,1:spdim))
        write(nout(myproc),*) ' min=',minval(SP_W(1:nlevmod,1:spdim)),' minloc ',minloc(SP_W(1:nlevmod,1:spdim))
        write(nout(myproc),*) ' sum=',sum(SP_W(1:nlevmod,1:spdim))

        write(nout(myproc),*) 'SPT @task ',mytask,' from task  0'
        write(nout(myproc),*) ' max=',maxval(SPT(1:nlevmod,1:spdim)),' maxloc ',maxloc(SPT(1:nlevmod,1:spdim))
        write(nout(myproc),*) ' min=',minval(SPT(1:nlevmod,1:spdim)),' minloc ',minloc(SPT(1:nlevmod,1:spdim))
        write(nout(myproc),*) ' sum=',sum(SPT(1:nlevmod,1:spdim))

        write(nout(myproc),*) 'SPPS @task ',mytask,' from task  0'
        write(nout(myproc),*) ' max=',maxval(SPPS(1:spdim)),' maxloc ',maxloc(SPPS(1:spdim))
        write(nout(myproc),*) ' min=',minval(SPPS(1:spdim)),' minloc ',minloc(SPPS(1:spdim))
        write(nout(myproc),*) ' sum=',sum(SPPS(1:spdim))

        endif

        END SELECT

        if ( lprint ) call flush(nout(myproc))

        end subroutine ReceiveSPFields
