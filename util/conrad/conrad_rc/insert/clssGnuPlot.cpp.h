/*
template < class T >
clssGnuPlot<T>::clssGnuPlot()
{
    this->__volscn = NULL;
    this->__nx= 0;  
    this->__ny= 0;
}
*/
//---------------------------------------------------------------------------//
template < class T >
clssGnuPlot<T>::clssGnuPlot(int nx, int ny)
{
    this->__volscn = NULL;
    this->__nx= nx;  
    this->__ny= ny;
}
//---------------------------------------------------------------------------//
template < class T >
int clssGnuPlot<T>::printGNU(FILE* F, int Lx, int Ly, T **data)
{
//printf("GNUPLOT\n");
    float fn[Lx+1];
    int i, j;
    float fl;
    fn[0]=static_cast<float>(Lx);
    for (i=1;i<Lx+1;i++)
    {
        fn[i]=i;
    }
    fwrite(&fn[0],sizeof(float),Lx+1,F);
    for (j=Ly-1;j>-1;j--)
    {
        fn[0]=Ly-j;
        for (i=0;i<Lx;i++)
        {
        fn[i+1]= static_cast<float>( data[j][i]);
        }
        fwrite(&fn[0],sizeof(float),Lx+1,F);
    }
}
//---------------------------------------------------------------------------//
template < class T >
int clssGnuPlot<T>::Write()
{

//    cout << endl;
//    cout << "clssGnuPlot<T>::Write()"<<endl;
//    cout<< " sweep= "<<this->fixedSweep<<"  data type: "<<DataName[this->fixedType];
    cout << endl;

    T **l_data;
    int bff_size = (*this->__volscn)[this->fixedSweep][this->fixedType].BufferSize();

//cout << "bff_size = "<< bff_size << endl;

    l_data = (T **)calloc(1, sizeof(T*));
    *l_data = (T *)calloc( bff_size , sizeof(T) );

    ((*this->__volscn)[this->fixedSweep])[this->fixedType].GetData( l_data, bff_size );

//cout <<"!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!"<<endl;
    ((*this->__volscn)[this->fixedSweep])[this->fixedType].PrintVals(20,10,10);
/*
    for (int i=0; i< bff_size; i++)
    {
        cout<< " "<<(*l_data)[i] ;
        if ( (i%10)==0)
        cout <<endl;
    }
        cout <<endl;
*/
//cout <<"!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!"<<endl;


    int Lx = (*this->__volscn)[this->fixedSweep].Geometry().Qn_point(X);
    int Ly = (*this->__volscn)[this->fixedSweep].Geometry().Qn_point(Y);
    T **data_xy;
    data_xy = (T**) calloc( Ly, sizeof(T*));
    data_xy[0] = *l_data;
    for (int j = 1; j < Ly; j++)
    {
        data_xy[j] = data_xy[j-1] + Lx;
    for (int i=0; i< Lx; i++)
    {
        cout<< " "<<data_xy[j][i] ;
    }
        cout <<endl;
    }

        cout <<endl;

    printGNU( F_xy,  Lx,  Ly, data_xy);

    free(data_xy);
    free(*l_data);
    free(l_data);

//    (*__volscn)[this->fixedSweep].Opis(this->fixedType);

}
//---------------------------------------------------------------------------//
template < class T >
int clssGnuPlot<T>::Write(int i)
{

    
//    printGNU(F_xy,  Lx,  Ly, XYprojection);
}
//---------------------------------------------------------------------------//

template < class T >
int clssGnuPlot<T>::Write(const char *dir, const char *filename)
{

    char s[255], ssw[255], sout[255], gplot[255], sy[256];

    strcpy(__filen,dir);
//    if ( dir[strlen(dir)-1] !='/') strcat(__filen,"/");
    strcat(__filen,filename);

    int i, i1, i2;
    int t, t1 , t2;

    if ( this->fixedSweep < 0 ) 
    {
        i1 = 0;
        i2 = this->__volscn->NumberOfSweeps();
    }
    else
    {
        i1 = this->fixedSweep;
        i2 = i1 + 1;
    }

cout << " i1 = "<< i1 << "  i2 = "<<i2<<endl;

    for( i = i1; i < i2; i++ )
    {
        this->fixedSweep = i;
        if (this->fixedType == NODATA) 
        {
            t1 = 0;
            t2 = (*this->__volscn)[i].NumberOfRDT();
        }
        else
        {
           for (t = 0; t < (*this->__volscn)[i].NumberOfRDT(); t++)

            if ( (*this->__volscn)[i][t].RadarDataType.RDT() == this->fixedType)
            {
                t1 = t;
                break;
            }
            t2 = t1 + 1;

        }


        for (t = t1; t < t2; t++)
        {
            this->fixedType = (*this->__volscn)[i][t].RadarDataType.RDT();
            
                sprintf(ssw,".%s_%2.2d", DataName[this->fixedType ], i );
                strcpy(s,__filen);
                strcat(s,ssw);
                if (NULL!=(F_xy=fopen(s,"w") ) )
                {
                Write();
                fclose(F_xy);

    strcpy(sout,s);
    strcat(sout,".png");
    strcpy(gplot,"");
    strcat( gplot,"ppi.gplot" );
    FILE *Fo=fopen(gplot,"w");
    if (Fo )
    {
    fprintf(Fo,"set terminal png");fprintf(Fo,"\n");
    fprintf(Fo,"set key on");fprintf(Fo,"\n");
    fprintf(Fo,"set output \"%s\"",sout);fprintf(Fo,"\n");
    fprintf(Fo,"set xlabel \"X\"");fprintf(Fo,"\n");
    fprintf(Fo,"set xlabel \"Y\"");fprintf(Fo,"\n");
    fprintf(Fo,"set title \"%s\" ",s);fprintf(Fo,"\n");

    fprintf(Fo,"set label \"date:  \" at -300, 625 ");
    fprintf(Fo,"\n");
    fprintf(Fo,"set label \"time:  \" at -300, 600 ");
    fprintf(Fo,"\n");

    int icoord = FixedCoordinate[((*this->__volscn)[i].Geometry()).swt()];
    clssRadarSweepGeometry g;
    g  = ((*this->__volscn)[i]).Geometry();

    fprintf(Fo,"set label \"elevation: %5.1f \" at -300, 575 ", g.Qmin(CoordSystem[g.swt()][icoord]) );
    fprintf(Fo,"\n");

    fprintf(Fo,"set view 0, 0, 1, 1");fprintf(Fo,"\n");
    fprintf(Fo,"set xyplane 1.5");fprintf(Fo,"\n");
    fprintf(Fo,"set view map");fprintf(Fo,"\n");
    fprintf(Fo,"set cntrparam levels auto 4");fprintf(Fo,"\n");
    fprintf(Fo,"set size ratio 1");fprintf(Fo,"\n");
    fprintf(Fo,"set pm3d map");fprintf(Fo,"\n");

    if ( this->fixedType==VEL)
    fprintf(Fo,"splot [%f:%f] [%f:%f] [0:255]  \"%s\" binary",
    g.Qmin(X), g.Qmax(X), g.Qmin(Y), g.Qmax(Y),s);
    else if (this->fixedType==DBT || this->fixedType==DBZ )
    fprintf(Fo,"splot [%f:%f] [%f:%f] [0:254]  \"%s\" binary",
    g.Qmin(X), g.Qmax(X), g.Qmin(Y), g.Qmax(Y),s);

    fprintf(Fo,"\n");
    fclose(Fo);

    strcpy(sy,"gnuplot ");
    strcat( sy, gplot );
    try
    {
        system( sy );
    }catch (exception& e)
    {
    }

        }//if (Fo )

                }//if (NULL!=(F_xy=fopen(s,"w") ) )
            //Write();
        }//for (t = t1; t < t2; t++)
            
            


    }//for( i = i1; i < i2; i++ )
    this->fixedType = NODATA;
    this->fixedSweep = -1;

}

