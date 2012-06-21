/* Calling Sequence:

        call mpe_init(ldtrmsg,kerror)

*/

#include "./include/vpp_mplib.h"
#include "./include/Header.h"
#include "./include/mpe.h"
#ifdef TRACE
#include "./include/mpetrace.h"
#endif

PUBLIC void mpe_init_(
                       int *ldtrmsg,
                       int *kerror
                     ) 
    BEGIN

        int status;
        int slaves_nbr;
        PEn   *pes;
        PROC   procs[MAX_PES];
        int i;
        int outstanding, top, middle, to, from;

        _MPE_trace=FALSE;

#ifdef TRACE
        if(getenv("MPE_TRACE") != NIL) _MPE_trace=TRUE;
#endif

        status = VPP_Init(MASTER);

        if( status != NULL ) 
           BEGIN
              fprintf(stderr,"mpe_init: Unable to Initialise Master\n");
              *kerror = status;
              return;
           END

        pes = VPP_GetPeList (&slaves_nbr);

        _MPE_nbr = slaves_nbr + 1 ;
 
        status = VPP_StartNodes (pes,slaves_nbr,procs,slaves_nbr,"");

        if( status != NULL ) 
           BEGIN
              fprintf(stderr,"mpe_init: Unable to Start Nodes\n");
              *kerror = status;
              return;
           END

        _MPE_me = VPP_MyProc() + 1;
        if (_MPE_me == 1)
           BEGIN
              status = VPP_NodesReady  (procs,slaves_nbr);
              if( status != NULL ) 
                 BEGIN
                    fprintf(stderr,"mpe_init: Bad Status from NodesReady\n");
                    *kerror = status;
                    return;
                 END
           END
        else
           BEGIN
              status = VPP_Init(NODE);
              if( status != NULL )
                 BEGIN
                    fprintf(stderr,"mpe_init: Unable to Initialise Node %d\n",
                                    _MPE_me);
                    *kerror = status;
                    return;
                 END
           END
      
        _MPE_sizeof[0]=1;      /* byte       */
        _MPE_sizeof[1]=4;      /* integer    */
        _MPE_sizeof[2]=8;      /* real (-Ad) */
        _MPE_sizeof[3]=8;      /* double     */
        _MPE_sizeof[4]=4;      /* logical    */
        _MPE_sizeof[5]=4;      /* integer*4  */

/* Barrier setup */

        for(i=0;i<16;i++) _MPE_barrier[i] = 0;

        i = 0;
        outstanding = 1;
        top = _MPE_nbr;
        if(_MPE_nbr == 1) outstanding = 0;
 
        while(outstanding)
          BEGIN
 
          middle = ( top + 1 )/2;
 
          if(_MPE_me > middle)
             BEGIN
             to = _MPE_me - middle - 1 ;
             _MPE_barrier[i]=to+1;
             i= i + 1;
             outstanding = 0;
             END
          else
             BEGIN
             if(_MPE_me + middle <= top )
               BEGIN
               from = _MPE_me + middle - 1;
               _MPE_barrier[i]=-(from+1);
               i= i + 1;
               END
             END
 
          top = middle;
          if(top == 1) outstanding = 0;
          END

        outstanding = 1;
        middle = 1;
        top = 2;
        if(_MPE_nbr == 1) outstanding = 0;
 
        while(outstanding)
          BEGIN
 
          if((_MPE_me > middle ) & (_MPE_me <= top))
            BEGIN
            from = _MPE_me - middle -1;
            _MPE_barrier[i]=-(from+1);
            i= i + 1;
            END
          else
            BEGIN
            if(_MPE_me <= middle)
              BEGIN
              to = _MPE_me + middle -1;
              if(to < _MPE_nbr )
                BEGIN
                 _MPE_barrier[i]=to+1;
                 i= i + 1;

                END
              END
            END
 
          middle = top;
          top = top*2;
          if( middle >= _MPE_nbr) outstanding = 0;
          END

#ifdef TRACE
        if(_MPE_trace == TRUE) (void) mpe_openlog();
#endif
        *kerror = OK;
        return;
    END
