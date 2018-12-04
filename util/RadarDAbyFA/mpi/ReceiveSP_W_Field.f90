        subroutine ReceiveSP_W_Field

        use mod_kons,  only : jpim
        use mod_domain, only : nlevmod, GMVSPVD 
        use mod_flds, only : iptsparr, SPVD

        use mod_mpi
        use mod_luio, only : nout 

        implicit none

        integer(kind=jpim) :: ic, jtsk, count, tag, ierror, isp1, isp2, spdim
        logical :: lprint=.TRUE.

        ierror=0

        SELECT CASE (mytask)

        CASE ( 0 )

        nrecvspcks=0

        RECVMPI : do jtsk=0,ntasks-1

        isp1=iptsparr(jtsk+1,1)
        isp2=iptsparr(jtsk+1,2)
        spdim=iptsparr(jtsk+1,3)

        if ( jtsk == mytask ) then

        GMVSPVD(1:nlevmod,isp1:isp2)  = SPVD(1:nlevmod,1:spdim) 

        cycle RECVMPI

        endif

        nrecvspcks=nrecvspcks+1

        tag=3000+jtsk
        count=spdim*nlevmod
        call MPI_RECV(GMVSPVD(1:nlevmod,isp1:isp2),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,mpistatus,ierror)

        if ( lprint ) then

        write(nout(myproc),*) 'ReceiveSP_W_Field : GMVSP_W @task 0 from task ',jtsk
        write(nout(myproc),*) 'ReceiveSP_W_Field : max=',maxval(GMVSPVD(1:nlevmod,isp1:isp2)),' maxloc ',maxloc(GMVSPVD(1:nlevmod,isp1:isp2))
        write(nout(myproc),*) 'ReceiveSP_W_Field : min=',minval(GMVSPVD(1:nlevmod,isp1:isp2)),' minloc ',minloc(GMVSPVD(1:nlevmod,isp1:isp2))
        write(nout(myproc),*) 'ReceiveSP_W_Field : sum=',sum(GMVSPVD(1:nlevmod,isp1:isp2))

        endif 

        enddo RECVMPI

        END SELECT

        if ( lprint ) call flush(nout(myproc))

        end subroutine ReceiveSP_W_Field 
