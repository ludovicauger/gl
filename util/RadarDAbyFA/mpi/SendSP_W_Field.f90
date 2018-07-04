        subroutine SendSP_W_Field 

        use mod_kons,  only : jpim
        use mod_domain, only : nlevmod, GMVSPVD 
        use mod_flds, only : iptsparr, SPVD 

        use mod_mpi
        use mod_luio, only : nout

        implicit none
     
        integer(kind=jpim) :: jtsk, count, tag, ierror, isp1, isp2, spdim 
        logical :: lprint=.TRUE.

        ierror=0

        SELECT CASE ( mytask ) 

        CASE ( 1: )

        spdim=iptsparr(mytask+1,3)

        tag=3000+mytask
        count=spdim*nlevmod
        call MPI_SEND(SPVD(1:nlevmod,1:spdim),count,MPI_REAL8,0,tag,MPI_COMM_WORLD,ierror)

        if ( lprint ) then
 
        write(nout(myproc),*) 'SendSP_W_Field: SP_W @task ',mytask,' sent to task 0'
        write(nout(myproc),*) 'SendSP_W_Field: max=',maxval(SPVD(1:nlevmod,1:spdim)),' maxloc ',maxloc(SPVD(1:nlevmod,1:spdim))
        write(nout(myproc),*) 'SendSP_W_Field: min=',minval(SPVD(1:nlevmod,1:spdim)),' minloc ',minloc(SPVD(1:nlevmod,1:spdim))
        write(nout(myproc),*) 'SendSP_W_Field: sum=',sum(SPVD(1:nlevmod,1:spdim))

        endif

        END SELECT

        if ( lprint ) call flush(nout(myproc))

        end subroutine SendSP_W_Field 
