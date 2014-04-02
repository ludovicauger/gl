#----------------------------------------------------------------------------------------------------#
# This MetPy script is used to plot minimization diagnostics from json files
#
# 
# 20121011 P. Laloyaux original code
#----------------------------------------------------------------------------------------------------#
#
# Execution:
#
# python2.7 plot_min_diag.py $EXPVER $ERAPRODUCTS $TMPDIR $INITIME $BASETIME
# For example:
# python2.7 plot_min_diag.py 1673 /scratch/er/erpl/monitor /scratch/er/erpl/ 1899010100 1899013100
# python2.7 plot_min_diag.py 1730 /scratch/er/erpl/monitor /scratch/er/erpl/ 1979010100 1980063000
#
# where $EXPVER      : number of experiment
#       $ERAPRODUCTS : directory to save the json file
#       $TMPDIR      : temporary directory (currently not used)
#       $INITIME     : starting date of the considered time interval 
#       $BASETIME    : finishing date of the considered time interval 
#
# the log files are assumed to be stored in ec:/ERAS/era20c/$EXPVER
#----------------------------------------------------------------------------------------------------#


from numpy import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from MetPy import DateSequence
import sys
sys.path.append("/home/er/erpl/Python") 
import simplejson as json
import os
import datetime


figure_fmt='.ps'
figure_opt={'orientation':'landscape'}

def retrieve_monthly_data(data,list_jsonlabel,list_jsonkey,month,yyyy,error_message):

    # counter for the days
    ind=0   
    for date in month:  
        # counter for the columns
        col=0
        for jsonlabel in list_jsonlabel:
            json_file=rootdir+"min_diag/data/"+yyyy+"/minimization_"+str(date)+"_"+jsonlabel+".json"
            # check if the jsonfile exists
            if os.path.exists(json_file):
                mydict=json.load(open(json_file,"r"))
                for key in list_jsonkey:
                    if key in mydict:
                        try:
                            data[ind,col]=mydict[key]
                        except ValueError:
                            s=mydict[key]
                            s=s.replace('+','e+')
                            s=s.replace('-','e-')
                            data[ind,col]=s
                    col=col+1
            else:
                os.system("date >> "+missing_file_list)
                os.system("echo "+json_file+" "+error_message+" >> "+missing_file_list)
                for key in list_jsonkey:
                    data[ind,col]=0
                    col=col+1
        ind=ind+1

def retrieve_decade_data(data,list_jsonlabel,list_jsonkey,decade_sequence,error_message):

    # counter for the days
    ind=0   
    for date in decade_sequence:
        # retrieve the year of the date
        yyyy = str(date)[0:4]
        # counter for the columns
        col=0
        for jsonlabel in list_jsonlabel:
            json_file=rootdir+"min_diag/data/"+yyyy+"/minimization_"+str(date)+"_"+jsonlabel+".json"
            # check if the jsonfile exists
            if os.path.exists(json_file):
                mydict=json.load(open(json_file,"r"))
                for key in list_jsonkey:
                    if key in mydict:
                        try:
                            data[ind,col]=mydict[key]
                        except ValueError:
                            s=mydict[key]
                            s=s.replace('+','e+')
                            s=s.replace('-','e-')
                            data[ind,col]=s
                    col=col+1
            else:
                #os.system("date >> "+missing_file_list)
                #os.system("echo "+json_file+" "+error_message+" >> "+missing_file_list)
                for key in list_jsonkey:
                    data[ind,col]=0.0
                    col=col+1
        ind=ind+1

#----------------------------------------------------------------------------------------------------#
#                                         tick_leap_year                                             #
#----------------------------------------------------------------------------------------------------# 
def tick_leap_year(initial_yyyy,final_yyyy,xtick):
     temp=0
     for i in range(int(initial_yyyy),int(final_yyyy)+1,1):
         
         if (i%4==0 and i%100!=0) or (i%400==0):             
             xtick.append(temp)
             temp=temp+366
         else:             
             xtick.append(temp)
             temp=temp+365


#----------------------------------------------------------------------------------------------------#
#                                          JO/n                                                      #
#----------------------------------------------------------------------------------------------------#
def plot_decrease(month,yyyy,experiment_id): 

    list_jsonlabel=['uptraj_0_ifsmin','uptraj_1_ifsmin']
    list_jsonkey=['Jo/n_initial','Jo/n_final']   
    error_message="missing for cost function diagnostic"

    data=zeros([len(month),len(list_jsonlabel)*len(list_jsonkey)])
    retrieve_monthly_data(data,list_jsonlabel,list_jsonkey,month,yyyy,error_message)
    print "data for Jo/n diagnostic"
    print data

    fig = plt.figure(figsize=(10,6), dpi=600) 

    x=array(range(0,5*len(month),5)) 
    plt.bar(x,data[:,0],width=0.75,color='orange',label='Jo/n initial')
    x=x+0.75
    plt.bar(x,data[:,1],width=0.75,color='green',label='Jo/n final')
    x=x+1.25
    plt.bar(x,data[:,2],width=0.75,color='orange')
    x=x+0.75
    plt.bar(x,data[:,3],width=0.75,color='green') 
    
    plt.title("Time series of JO/n value (only active data) for Exp. "+str(experiment_id)+"\n Left bars for the first outer iteration, right bars for the second outer iteration")
    plt.xlabel("Sequence of data assimilation problem for "+yyyy+'/'+mm)
    plt.ylabel("JO/n Value")
    plt.legend(loc='upper left')    
    plt.xticks( range(0,5*len(month),5), range(1,len(month)+1,1))
    plt.xlim([0, 5*len(month)])

    #fig.show()    
    # save the plot in the good directory
    fig.savefig(workdir+'/'+yyyy+'/'+"decrease"+'_'+yyyymm+figure_fmt,**figure_opt)
    
    
#----------------------------------------------------------------------------------------------------#
#                                        Gradient                                                    #
#----------------------------------------------------------------------------------------------------#
def plot_gradient(month,yyyy,experiment_id):    

    list_jsonlabel=['uptraj_0_ifsmin','uptraj_1_ifsmin']
    list_jsonkey=['ratio_gradient']   
    error_message="missing for gradient diagnostic"

    data=zeros([len(month),len(list_jsonlabel)*len(list_jsonkey)])
    retrieve_monthly_data(data,list_jsonlabel,list_jsonkey,month,yyyy,error_message)
    print "data for gradient diagnostic"
    print data

    fig = plt.figure(figsize=(10,6), dpi=600) 
    ax = fig.add_subplot(111)    
    ax.set_yscale('log')
    x=array(range(0,5*len(month),5))  
    plt.bar(x,data[:,0],width=0.75,color='Brown',label='Gradient ratio')
    x=x+1.25
    plt.bar(x,data[:,1],width=0.75,color='Brown')
        
    plt.title("Time series of ratio final/initial gradient norm of 4DVAR function for Exp. "+str(experiment_id)+"\n Left bar for the first outer iteration, right bar for the second outer iteration")
    plt.xlabel("Sequence of data assimilation problem for "+yyyy+'/'+mm)
    plt.ylabel("Gradient ratio")
    plt.legend(loc='upper left')    
    plt.xticks( range(0,5*len(month),5), range(1,len(month)+1,1))    
    plt.xlim([0, 5*len(month)])
    plt.ylim(1.0e-4,1.0e2)    
    #fig.show()    
    # save the plot in the good directory
    fig.savefig(workdir+'/'+yyyy+'/'+"gradient"+'_'+yyyymm+figure_fmt,**figure_opt)


#----------------------------------------------------------------------------------------------------#
#                                       Observations                                                 #
#----------------------------------------------------------------------------------------------------#
def plot_observations(month,yyyy,experiment_id):    

    list_jsonlabel=['uptraj_0_ifsmin','uptraj_1_ifsmin']
    list_jsonkey=['observations']   
    error_message="missing for observation diagnostic"

    data=zeros([len(month),len(list_jsonlabel)*len(list_jsonkey)])
    retrieve_monthly_data(data,list_jsonlabel,list_jsonkey,month,yyyy,error_message)
    print "data for observation diagnostic"
    print data

    fig = plt.figure(figsize=(10,6), dpi=600) 
    x=array(range(0,5*len(month),5))  
    plt.bar(x,data[:,0],width=0.75,color='olive',label='Number of observations')
    x=x+1.25
    plt.bar(x,data[:,1],width=0.75,color='olive')
    
    plt.title("Time series of number of (active) observations for Exp. "+str(experiment_id)+"\n Left bar for the first outer iteration, right bar for the second outer iteration")
    plt.xlabel("Sequence of data assimilation problem for "+yyyy+'/'+mm)
    plt.ylabel("Number of observations")
    plt.legend(loc='upper left')    
    plt.xticks( range(0,5*len(month),5), range(1,len(month)+1,1))    
    plt.xlim([0, 5*len(month)])    
    #fig.show()  
    # save the plot in the good directory
    fig.savefig(workdir+'/'+yyyy+'/'+"observations"+'_'+yyyymm+figure_fmt,**figure_opt)


#----------------------------------------------------------------------------------------------------#
#                                        Iterations                                                  #
#----------------------------------------------------------------------------------------------------#
def plot_iterations(month,yyyy,experiment_id):    

    list_jsonlabel=['uptraj_0_ifsmin','uptraj_1_ifsmin']
    list_jsonkey=['iterations','min_iterations','max_iterations']   
    error_message="missing for iteration diagnostic"

    data=zeros([len(month),len(list_jsonlabel)*len(list_jsonkey)])
    retrieve_monthly_data(data,list_jsonlabel,list_jsonkey,month,yyyy,error_message)
    print "data for iteration diagnostic"
    print data

    fig = plt.figure(figsize=(10,6), dpi=600)
    x=array(range(0,5*len(month),5))  
    plt.bar(x,data[:,0],width=0.75,color='YellowGreen',label='Number of iterations')
    x=x+1.25
    plt.bar(x,data[:,3],width=0.75,color='YellowGreen')
    ind=0
    place=0
    plt.plot([place,place+0.75],[data[ind,1],data[ind,1]],'b',linewidth=4,label='Minimum number of iterations')
    plt.plot([place,place+0.75],[data[ind,2],data[ind,2]],'r',linewidth=2.5,label='Maximum number of iterations')
    for date in month:
        plt.plot([place,place+0.5],[data[ind,1],data[ind,1]],'b',linewidth=4)
        plt.plot([place,place+0.5],[data[ind,2],data[ind,2]],'r',linewidth=2.5)    
        plt.plot([place+1.5,place+2],[data[ind,4],data[ind,4]],'b',linewidth=4.0)
        plt.plot([place+1.5,place+2],[data[ind,5],data[ind,5]],'r',linewidth=2.5)    
        ind=ind+1
        place=place+5        
    
    plt.title("Time series of number of Lanczos iterations for Exp. "+str(experiment_id)+"\n Left bars for the first outer iteration, right bars for the second outer iteration")
    plt.xlabel("Sequence of data assimilation problem for "+yyyy+'/'+mm)
    plt.ylabel("Number of iterations")
    plt.legend(loc='upper left')    
    plt.xticks( range(0,5*len(month),5), range(1,len(month)+1,1))    
    plt.xlim([0, 5*len(month)])
    plt.ylim([0, 50])    
    #fig.show()  
    # save the plot in the good directory
    fig.savefig(workdir+'/'+yyyy+'/'+"iterations"+'_'+yyyymm+figure_fmt,**figure_opt)           


#----------------------------------------------------------------------------------------------------#
#                                       Pressures                                                    #
#----------------------------------------------------------------------------------------------------#
def plot_pressures(month,yyyy,experiment_id):    

    list_jsonlabel=['uptraj_0_ifsmin']
    list_jsonkey=['total_ps','unbal_ps']   
    error_message="missing for pressure diagnostic"

    data=zeros([len(month),len(list_jsonlabel)*len(list_jsonkey)])
    retrieve_monthly_data(data,list_jsonlabel,list_jsonkey,month,yyyy,error_message)
    print "data for pressure diagnostic"
    print data    

    # to avoid problem with missing data for the first day of the month
    fig = plt.figure(figsize=(10,6), dpi=600) 
    if data[0,0]==0 and data[0,1]==0:
        x=array(range(5,5*len(month),5)) 
        data=data[1:,:]
    else:
        x=array(range(0,5*len(month),5)) 
 
    plt.plot(x,data[:,0],label='Total ps',marker='o',linewidth=2)
    plt.plot(x,data[:,1],label='Unbal ps',marker='o',linewidth=2)
    
    plt.title("Time series of pressure for Exp. "+str(experiment_id))
    plt.xlabel("Sequence of data assimilation problem for "+yyyy+'/'+mm)
    plt.ylabel("Value")
    plt.legend(loc='upper left')    
    plt.xticks( range(0,5*len(month),5), range(1,len(month)+1,1))    
    plt.xlim([0, 5*len(month)])    
    #fig.show()  
    # save the plot in the good directory
    fig.savefig(workdir+'/'+yyyy+'/'+"pressures"+'_'+yyyymm+figure_fmt,**figure_opt)



#----------------------------------------------------------------------------------------------------#
#                                    Temperature Profile                                             #
#----------------------------------------------------------------------------------------------------#
def plot_temperatures(month,yyyy,experiment_id): 


    list_jsonlabel=['uptraj_0_ifsmin']
    list_jsonkey=['T']   
    error_message="missing for temperature diagnostic"
    
    data=zeros([91,len(month)])
    
    ind=0
    for date in month:  
        # counter for the columns
        col=0
        for jsonlabel in list_jsonlabel:
            json_file=rootdir+"min_diag/data/"+yyyy+"/minimization_"+str(date)+"_"+jsonlabel+".json"
            # check if the jsonfile exists
            if os.path.exists(json_file):
                mydict=json.load(open(json_file,"r"))
                for key in list_jsonkey:
                    level=91
                    for i in range(0,91):
                        level=level-1 # the level 91 must be located at the bottom
                        data[i,ind]=mydict[key][level]                  
            else:
                os.system("date >> "+missing_file_list)
                os.system("echo "+json_file+" "+error_message+" >> "+missing_file_list)
                for key in list_jsonkey:
                    level=91
                    for i in range(0,91):
                        level=level-1 # the level 91 must be located at the bottom
                        data[i,ind]=0

        ind=ind+1
    
    print "data for temperature standard deviation profile diagnostic"
    print data    

    fig = plt.figure(figsize=(10,6), dpi=600)  
    out_pcolor=plt.pcolor(data)
    plt.colorbar(out_pcolor)
    plt.title("Time series of temperature standard deviation profile for Exp. "+str(experiment_id))
    plt.xlabel("Sequence of data assimilation problem for "+yyyy+'/'+mm)
    plt.ylabel("Level")
    plt.xticks( range(0,len(month),2), range(1,len(month)+1,2))    
    plt.yticks( range(0,91,5), range(91,0,-5))    
    plt.xlim([0, len(month)])    
    #fig.show()  
    # save the plot in the good directory
    fig.savefig(workdir+'/'+yyyy+'/'+"temperature_profile"+'_'+yyyymm+figure_fmt,**figure_opt)


#----------------------------------------------------------------------------------------------------#
#                                 Cost functions - GREPCOST                                          #
#----------------------------------------------------------------------------------------------------#
def plot_cost_functions(month,yyyy,experiment_id):    

    list_jsonlabel=['uptraj_0_ifsmin','uptraj_1_ifsmin']
    list_jsonkey=['JO_INIT','JO_FINAL','JB_INIT','JB_FINAL','JC_INIT','JC_FINAL','JP_INIT','JP_FINAL']   
    error_message="missing for cost function diagnostic"

    data=zeros([len(month),len(list_jsonlabel)*len(list_jsonkey)])
    retrieve_monthly_data(data,list_jsonlabel,list_jsonkey,month,yyyy,error_message)
    print "data for cost function diagnostic"
    print data    

    # to avoid problem with missing data for the first day of the month
    if max(data[0,:])==0: 
        x=array(range(5,5*len(month),5)) 
        data=data[1:,:]
    else:
        x=array(range(0,5*len(month),5))     
   
    fig = plt.figure(figsize=(10,6), dpi=600) 
    ax = plt.subplot(111)
    # more space at the bottom of the plot
    plt.subplots_adjust(left=0.1, right=0.9, top=0.9, bottom=0.15)

    ### JO ###
    plt.semilogy(x,data[:,0],label='JO uptraj_0/ifsmin initial',color='b',linestyle=':',linewidth=1)    
    plt.semilogy(x,data[:,1],label='JO uptraj_0/ifsmin final',color='b',linestyle=':',marker='s',markersize=3,linewidth=1)
    plt.semilogy(x,data[:,8],label='JO uptraj_1/ifsmin initial',color='b',linestyle='-',linewidth=1)    
    plt.semilogy(x,data[:,9],label='JO uptraj_1/ifsmin final',color='b',marker='o',markersize=3,linewidth=1)
    ### JB ###
    if max(data[:,2])==0:
        text_label="JB uptraj_0/ifsmin initial = 0"
    else:
        text_label="JB uptraj_0/ifsmin initial"
    plt.semilogy(x,data[:,2],label=text_label,color='r',linestyle=':',linewidth=1)
    if max(data[:,3])==0:
        text_label="JB  uptraj_0/ifsmin final = 0"
    else:
        text_label="JB  uptraj_0/ifsmin final"
    plt.semilogy(x,data[:,3],label=text_label,color='r',linestyle=':',marker='s',markersize=3,linewidth=1)
    if max(data[:,10])==0:
        text_label="JB uptraj_1/ifsmin initial = 0"
    else:
        text_label="JB uptraj_1/ifsmin initial"
    plt.semilogy(x,data[:,10],label=text_label,color='r',linestyle='-',linewidth=1)    
    if max(data[:,11])==0:
        text_label="JB uptraj_1/ifsmin final = 0"
    else:
        text_label="JB uptraj_1/ifsmin final"
    plt.semilogy(x,data[:,11],label=text_label,color='r',linewidth=1,marker='o',markersize=3)
    ### JC ###
    if max(data[:,4])==0:
        text_label="JC uptraj_0/ifsmin initial = 0"
    else:
        text_label="JC uptraj_0/ifsmin initial"
    plt.semilogy(x,data[:,4],label=text_label,color='g',linestyle=':',linewidth=1)
    if max(data[:,5])==0:
        text_label="JC uptraj_0/ifsmin final = 0"
    else:
        text_label="JC uptraj_0/ifsmin final"
    plt.semilogy(x,data[:,5],label=text_label,color='g',linestyle=':',marker='s',markersize=3,linewidth=1)
    if max(data[:,12])==0:
        text_label="JC uptraj_1/ifsmin initial = 0"
    else:
        text_label="JC uptraj_1/ifsmin initial"
    plt.semilogy(x,data[:,12],label=text_label,color='g',linestyle='-',linewidth=1)    
    if max(data[:,13])==0:
        text_label="JC uptraj_1/ifsmin final = 0"
    else:
        text_label="JC uptraj_1/ifsmin final"
    plt.semilogy(x,data[:,13],label=text_label,color='g',linewidth=1,marker='o',markersize=3)
    ### JP ###
    if max(data[:,6])==0:
        text_label="JP uptraj_0/ifsmin initial = 0"
    else:
        text_label="JP uptraj_0/ifsmin initial"
    plt.semilogy(x,data[:,6],label=text_label,color='k',linestyle=':',linewidth=1)
    if max(data[:,7])==0:
        text_label="JP uptraj_0/ifsmin final = 0"
    else:
        text_label="JP uptraj_0/ifsmin final"
    plt.semilogy(x,data[:,7],label=text_label,color='k',linestyle=':',marker='s',markersize=3,linewidth=1)
    if max(data[:,14])==0:
        text_label="JP uptraj_1/ifsmin initial = 0"
    else:
        text_label="JP uptraj_1/ifsmin initial"
    plt.semilogy(x,data[:,14],label=text_label,color='k',linestyle='-',linewidth=1)    
    if max(data[:,15])==0:
        text_label="JP uptraj_1/ifsmin final = 0"
    else:
        text_label="JP uptraj_1/ifsmin final"
    plt.semilogy(x,data[:,15],label=text_label,color='k',linewidth=1,marker='o',markersize=3)


    plt.title("Time series of incremental cost function values for Exp. "+str(experiment_id))
    plt.xlabel("Sequence of data assimilation problem for "+yyyy+'/'+mm)
    plt.ylabel("Cost function value")
    # Put a legend below current axis
    box = ax.get_position()
    ax.set_position([box.x0, box.y0 + box.height * 0.1,
                 box.width, box.height * 0.9])

    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.1), ncol=4,prop={'size':8})
  
    plt.xticks( range(0,5*len(month),5), range(1,len(month)+1,1))    
    plt.xlim([0, 5*len(month)])    
    #fig.show()  
    # save the plot in the good directory
    fig.savefig(workdir+'/'+yyyy+'/'+"cost_functions"+'_'+yyyymm+figure_fmt,**figure_opt)

#----------------------------------------------------------------------------------------------------#
#                                 Observations cost functions                                        #
#----------------------------------------------------------------------------------------------------#
def plot_observations_cost_functions(month,yyyy,experiment_id):    

    list_jsonlabel=['uptraj_0_ifstraj','uptraj_0_ifsmin','uptraj_1_ifstraj','uptraj_1_ifsmin','ifstraj']
    list_jsonkey=['JO_INIT','JO_FINAL']   
    error_message="missing for observation cost function diagnostic"

    data=zeros([len(month),len(list_jsonlabel)*len(list_jsonkey)])
    retrieve_monthly_data(data,list_jsonlabel,list_jsonkey,month,yyyy,error_message)
    print "data for observation cost function diagnostic"
    print data        
   
    fig = plt.figure(figsize=(10,6), dpi=600) 
    ax = fig.add_subplot(111)
    ax.set_yscale('log')
   
    x=array(range(0,5*len(month),5)) 
    plt.bar(x,data[:,0],width=0.4,color='orangered',label='JO uptraj_0/ifstraj (all data)')
    x=x+0.4
    plt.bar(x,data[:,2],width=0.4,color='blue',label='JO uptraj_0/ifsmin initial')
    x=x+0.4
    plt.bar(x,data[:,3],width=0.4,color='green',label='JO uptraj_0/ifsmin final')
    x=x+1.0
    plt.bar(x,data[:,4],width=0.4,color='tomato',label='JO uptraj_1/ifstraj')
    x=x+0.4
    plt.bar(x,data[:,6],width=0.4,color='steelblue',label='JO uptraj_1/ifsmin initial')
    x=x+0.4
    plt.bar(x,data[:,7],width=0.4,color='mediumseagreen',label='JO uptraj_1/ifsmin final')
    x=x+1.0
    plt.bar(x,data[:,8],width=0.4,color='lightsalmon',label='JO ifstraj')
    
    plt.title("Time series of JO value for experiment "+str(experiment_id))
    plt.xlabel("Sequence of data assimilation problem for "+yyyy+'/'+mm)
    plt.ylabel("JO Value")
    #plt.legend(loc='upper left',ncol=3,prop={'size':8})
    plt.xticks( range(0,5*len(month),5), range(1,len(month)+1,1))
    plt.xlim([0, 5*len(month)])
    if data.max()>1e15:
        plt.ylim(ymax=1e15)
    # Put a legend below current axis
    box = ax.get_position()
    ax.set_position([box.x0, box.y0 + box.height * 0.1,
                 box.width, box.height * 0.9])
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.1), ncol=3,prop={'size':8})    
    
    #fig.show()     
    # save the plot in the good directory
    fig.savefig(workdir+'/'+yyyy+'/'+"monitor_JO"+'_'+yyyymm+figure_fmt,**figure_opt)

#----------------------------------------------------------------------------------------------------#
#                                           JC cost functions                                        #
#----------------------------------------------------------------------------------------------------#
def plot_jc_cost_functions(month,yyyy,experiment_id):    

  
    list_jsonlabel=['uptraj_0_ifstraj','uptraj_0_ifsmin','uptraj_1_ifstraj','uptraj_1_ifsmin','ifstraj']
    list_jsonkey=['JC_INIT','JC_FINAL']   
    error_message="missing for JC cost function diagnostic"

    data=zeros([len(month),len(list_jsonlabel)*len(list_jsonkey)])
    retrieve_monthly_data(data,list_jsonlabel,list_jsonkey,month,yyyy,error_message)
    print "data for JC cost function diagnostic"
    print data    
    
   
    fig = plt.figure(figsize=(10,6), dpi=600) 
    ax = fig.add_subplot(111)
    ax.set_yscale('log')

    x=array(range(0,5*len(month),5)) 
    plt.bar(x,data[:,0],width=0.4,color='orangered',label='JC uptraj_0/ifstraj')
    x=x+0.4
    #plt.bar(x,data[:,2]+1,width=0.0,color='blue',label='JC uptraj_0/ifsmin initial')
    x=x+0.4
    plt.bar(x,data[:,3],width=0.4,color='green',label='JC uptraj_0/ifsmin final')
    x=x+1.0
    #plt.bar(x,data[:,4],width=0.4,color='tomato',label='JC uptraj_1/ifstraj')
    x=x+0.4
    plt.bar(x,data[:,6],width=0.4,color='steelblue',label='JC uptraj_1/ifsmin initial')
    x=x+0.4
    plt.bar(x,data[:,7],width=0.4,color='mediumseagreen',label='JC uptraj_1/ifsmin final')
    x=x+1.0
    plt.bar(x,data[:,8],width=0.4,color='lightsalmon',label='JC ifstraj')
    
    plt.title("Time series of JC value for experiment "+str(experiment_id)+"\n JC uptraj_0/ifsmin initial = 0 and JC uptraj_1/ifstraj = 0")
    plt.xlabel("Sequence of data assimilation problem for "+yyyy+'/'+mm)
    plt.ylabel("JC Value")
    #plt.legend(loc='upper left',ncol=3,prop={'size':8})
    plt.xticks( range(0,5*len(month),5), range(1,len(month)+1,1))
    plt.xlim([0, 5*len(month)])
    plt.ylim([0.1, 100000])
    # Put a legend below current axis
    box = ax.get_position()
    ax.set_position([box.x0, box.y0 + box.height * 0.1,
                 box.width, box.height * 0.9])
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.1), ncol=3,prop={'size':8})
        
    #fig.show() 
    # save the plot in the good directory
    fig.savefig(workdir+'/'+yyyy+'/'+"monitor_JC"+'_'+yyyymm+figure_fmt,**figure_opt)

#----------------------------------------------------------------------------------------------------#
#                                 Cost functions - Decade                                            #
#----------------------------------------------------------------------------------------------------#
def plot_cost_functions_decade(initial_date,final_date,experiment_id):

    d = DateSequence(initial_date,final_date)
    initial_yyyy = str(initial_date)[0:4]
    final_yyyy = str(final_date)[0:4]

    list_jsonlabel=['uptraj_0_ifsmin','uptraj_1_ifsmin']
    list_jsonkey=['JO_INIT','JO_FINAL','JB_INIT','JB_FINAL','JC_INIT','JC_FINAL','JP_INIT','JP_FINAL']   
    error_message="missing for cost function diagnostic"

    data=zeros([len(d),len(list_jsonlabel)*len(list_jsonkey)])
    retrieve_decade_data(data,list_jsonlabel,list_jsonkey,d,error_message)
    print "data for cost function diagnostic (decade)"
    print data   
    # to avoid problem with missing data for the first day of the month
    if max(data[0,:])==0: 
        x=array(range(1,len(d))) 
        data=data[1:,:]
    else:
        x=array(range(0,len(d)))     

    fig = plt.figure(figsize=(10,6), dpi=600) 
    ax = plt.subplot(111)

    # more space at the bottom of the plot
    plt.subplots_adjust(left=0.1, right=0.9, top=0.9, bottom=0.15)

    ### JO ###
    plt.semilogy(x,data[:,0],label='JO uptraj_0/ifsmin initial',color='b',linewidth=0.3)    
    plt.semilogy(x,data[:,1],label='JO uptraj_0/ifsmin final',color='b',marker='s',markerfacecolor='brown',markersize=3,linewidth=0.3,markevery=(30,100))
    plt.semilogy(x,data[:,8],label='JO uptraj_1/ifsmin initial',color='b',marker='^',markerfacecolor='brown',markersize=3,linewidth=0.3,markevery=(60,100))    
    plt.semilogy(x,data[:,9],label='JO uptraj_1/ifsmin final',color='b',marker='o',markerfacecolor='brown',markersize=3,linewidth=0.3,markevery=(90,100))
    ### JB ###
    if max(data[:,2])==0:
        text_label="JB uptraj_0/ifsmin initial = 0"
    else:
        text_label="JB uptraj_0/ifsmin initial"
    plt.semilogy(x,data[:,2],label=text_label,color='r',linewidth=0.3)
    if max(data[:,3])==0:
        text_label="JB  uptraj_0/ifsmin final = 0"
    else:
        text_label="JB  uptraj_0/ifsmin final"
    plt.semilogy(x,data[:,3],label=text_label,color='r',marker='s',markerfacecolor='brown',markersize=3,linewidth=0.3,markevery=(30,100))
    if max(data[:,10])==0:
        text_label="JB uptraj_1/ifsmin initial = 0"
    else:
        text_label="JB uptraj_1/ifsmin initial"
    plt.semilogy(x,data[:,10],label=text_label,color='r',marker='^',markerfacecolor='brown',markersize=3,linewidth=0.3,markevery=(60,100))    
    if max(data[:,11])==0:
        text_label="JB uptraj_1/ifsmin final = 0"
    else:
        text_label="JB uptraj_1/ifsmin final"
    plt.semilogy(x,data[:,11],label=text_label,color='r',marker='o',markerfacecolor='brown',markersize=3,linewidth=0.3,markevery=(90,100))
    ### JC ###
    if max(data[:,4])==0:
        text_label="JC uptraj_0/ifsmin initial = 0"
    else:
        text_label="JC uptraj_0/ifsmin initial"
    plt.semilogy(x,data[:,4],label=text_label,color='g',linewidth=0.3)
    if max(data[:,5])==0:
        text_label="JC uptraj_0/ifsmin final = 0"
    else:
        text_label="JC uptraj_0/ifsmin final"
    plt.semilogy(x,data[:,5],label=text_label,color='g',marker='s',markerfacecolor='brown',markersize=3,linewidth=0.3,markevery=(30,100))
    if max(data[:,12])==0:
        text_label="JC uptraj_1/ifsmin initial = 0"
    else:
        text_label="JC uptraj_1/ifsmin initial"
    plt.semilogy(x,data[:,12],label=text_label,color='g',marker='^',markerfacecolor='brown',markersize=3,linewidth=0.3,markevery=(60,100))    
    if max(data[:,13])==0:
        text_label="JC uptraj_1/ifsmin final = 0"
    else:
        text_label="JC uptraj_1/ifsmin final"
    plt.semilogy(x,data[:,13],label=text_label,color='g',marker='o',markerfacecolor='brown',markersize=3,linewidth=0.3,markevery=(90,100))
    ### JP ###
    if max(data[:,6])==0:
        text_label="JP uptraj_0/ifsmin initial = 0"
    else:
        text_label="JP uptraj_0/ifsmin initial"
    plt.semilogy(x,data[:,6],label=text_label,color='k',linewidth=0.3)
    if max(data[:,7])==0:
        text_label="JP uptraj_0/ifsmin final = 0"
    else:
        text_label="JP uptraj_0/ifsmin final"
    plt.semilogy(x,data[:,7],label=text_label,color='k',marker='s',markerfacecolor='brown',markersize=3,linewidth=0.3,markevery=(30,100))
    if max(data[:,14])==0:
        text_label="JP uptraj_1/ifsmin initial = 0"
    else:
        text_label="JP uptraj_1/ifsmin initial"
    plt.semilogy(x,data[:,14],label=text_label,color='k',marker='^',markerfacecolor='brown',markersize=3,linewidth=0.3,markevery=(60,100))    
    if max(data[:,15])==0:
        text_label="JP uptraj_1/ifsmin final = 0"
    else:
        text_label="JP uptraj_1/ifsmin final"
    plt.semilogy(x,data[:,15],label=text_label,color='k',marker='o',markerfacecolor='brown',markersize=3,linewidth=0.3,markevery=(90,100))


    plt.title("Time series of incremental cost function values for Exp. "+str(experiment_id))
    #plt.xlabel("Date")
    plt.ylabel("Cost function value")
    # Put a legend below current axis
    box = ax.get_position()
    ax.set_position([box.x0, box.y0 + box.height * 0.1,
                 box.width, box.height * 0.9])

    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.1), ncol=4,prop={'size':8})
    
    # leap year are taken into account
    xtick=[]
    tick_leap_year(initial_yyyy,final_yyyy,xtick)
    print xtick
    ax.set_xticks(xtick) 
    
    ax.set_xticklabels(range(int(initial_yyyy),int(final_yyyy)+1,1)) 
    
    plt.xlim([0, 3660])   
    fig.savefig(workdir+'/lastdecade/'+"cost_functions"+'_'+initial_yyyy+'_'+str(int(initial_yyyy)+10)+figure_fmt,**figure_opt)

#----------------------------------------------------------------------------------------------------#
#                                       Pressures - Decade                                           #
#----------------------------------------------------------------------------------------------------#
def plot_pressures_decade(initial_date,final_date,experiment_id):

    d = DateSequence(initial_date,final_date)
    print "number of days in the current decade = "+str(len(d))
    initial_yyyy = str(initial_date)[0:4]
    final_yyyy = str(final_date)[0:4]

    list_jsonlabel=['uptraj_0_ifsmin']
    list_jsonkey=['total_ps','unbal_ps']   
    error_message="missing for pressure diagnostic"

    data=zeros([len(d),len(list_jsonlabel)*len(list_jsonkey)])
    retrieve_decade_data(data,list_jsonlabel,list_jsonkey,d,error_message)
    print "data for pressures diagnostic (decade)"
    print data  
    # to avoid problem with missing data for the first day of the month
    fig = plt.figure(figsize=(10,6), dpi=600) 
    ax = plt.subplot(111)

    if data[0,0]==0 and data[0,1]==0:
        x=array(range(1,len(d))) 
        data=data[1:,:]
    else:
        x=array(range(0,len(d))) 
 
    plt.plot(x,data[:,0],label='Total ps',marker='o',linewidth=0.7,markersize=3,markevery=(1,100))
    plt.plot(x,data[:,1],label='Unbal ps',marker='o',linewidth=0.7,markersize=3,markevery=(1,100))
    
    plt.title("Time series of pressure for Exp. "+str(experiment_id))
    #plt.xlabel("Sequence of data assimilation problem for "+yyyy+'/'+mm)
    plt.ylabel("Value")
    plt.legend(loc='upper right')  
    
    # leap year are taken into account
    xtick=[]
    tick_leap_year(initial_yyyy,final_yyyy,xtick)
    ax.set_xticks(xtick) 
  
    ax.set_xticklabels(range(int(initial_yyyy),int(final_yyyy)+1,1)) 
    
    plt.xlim([0, 3660])   
    #fig.show()  
    # save the plot in the good directory
    fig.savefig(workdir+'/lastdecade/'+"pressures"+'_'+initial_yyyy+'_'+str(int(initial_yyyy)+10)+figure_fmt,**figure_opt)


#----------------------------------------------------------------------------------------------------#
#                                    Temperature Profile - Decade                                    #
#----------------------------------------------------------------------------------------------------#
def plot_temperatures_decade(initial_date,final_date,experiment_id):

    d = DateSequence(initial_date,final_date)

    initial_yyyy = str(initial_date)[0:4]
    final_yyyy = str(final_date)[0:4]

    list_jsonlabel=['uptraj_0_ifsmin']
    list_jsonkey=['T']   
    error_message="missing for temperature diagnostic"
    
    data=zeros([91,len(d)])

    x=array(range(0,len(d)))  
      
    ind=0
    for date in d:  
        yyyy = str(date)[0:4]
        # counter for the columns
        col=0
        for jsonlabel in list_jsonlabel:
            json_file=rootdir+"min_diag/data/"+yyyy+"/minimization_"+str(date)+"_"+jsonlabel+".json"
            # check if the jsonfile exists
            if os.path.exists(json_file):                
                mydict=json.load(open(json_file,"r"))
                for key in list_jsonkey:
                    level=91
                    for i in range(0,91):
                        level=level-1 # the level 91 must be located at the bottom
                        data[i,ind]=mydict[key][level]                  
            else:                
                os.system("date >> "+missing_file_list)
                os.system("echo "+json_file+" "+error_message+" >> "+missing_file_list)
                for key in list_jsonkey:
                    level=91
                    for i in range(0,91):
                        level=level-1 # the level 91 must be located at the bottom
                        data[i,ind]=0

        ind=ind+1
    
    
    print "data for temperature diagnostic (decade)"
    print data  
    fig = plt.figure(figsize=(10,6), dpi=600)  
    ax = plt.subplot(111)

    out_pcolor=plt.pcolor(data)
    plt.colorbar(out_pcolor)
    plt.title("Time series of temperature standard deviation profile for Exp. "+str(experiment_id))
    #plt.xlabel("Sequence of data assimilation problem for "+yyyy+'/'+mm)
    plt.ylabel("Level")

    # leap year are taken into account
    xtick=[]
    tick_leap_year(initial_yyyy,final_yyyy,xtick)
    ax.set_xticks(xtick) 
  
    ax.set_xticklabels(range(int(initial_yyyy),int(final_yyyy)+1,1)) 
    
    plt.xlim([0, 3660])  
    #fig.show()  
    # save the plot in the good directory
    fig.savefig(workdir+'/lastdecade/'+"temperature_profile"+'_'+initial_yyyy+'_'+str(int(initial_yyyy)+10)+figure_fmt,**figure_opt)

######################################################################################################
#                                 BEGINING OF PLOT_MIN_DIAG.PY                                       #
######################################################################################################


# path information
experiment_id=sys.argv[1]
rootdir=sys.argv[2]+"/"+experiment_id+"/"
workdir=rootdir+"min_diag/plots"
tmpdir=sys.argv[3]

print "Path information:"
print "  rootdir :"+rootdir
print "  workdir :"+workdir
print "  tmpdir :"+tmpdir

missing_file_list = workdir+"/missing_file_list"

# Interval of time
initime=sys.argv[4]
basetime=sys.argv[5]
initime=str(initime)[0:8]
basetime=str(basetime)[0:8]
end_of_month=['0131','0228','0229','0331','0430','0531','0630','0731','0831','0930','1031','1130','1231']

d = DateSequence(initime,basetime)
print "Date sequence:"
print "  From "+initime+" to "+basetime

os.chdir(workdir)

################
# monthly plot #
################

# first make a list with the last day of each month where some plots are missing
plot_logic=["cost_functions","decrease","gradient","iterations","observations","pressures","temperature_profile","monitor_JC","monitor_JO","cost_functions"]
dates_to_do=[]
for date in d: 
    yyyymm = str(date)[0:6]
    yyyy = str(date)[0:4]
    dd = str(date)[6:8]
    mmdd = str(date)[4:8]
    
    # end of month
    if (mmdd in end_of_month):
        #
        # !!! Replot all the diagnostics if lalreadydone=False
        #
        lalreadydone=True
        for diag in plot_logic:
            listing_save = workdir+'/'+yyyy+'/'+diag+'_'+yyyymm+figure_fmt
            # print listing_save
            lalreadydone=lalreadydone and os.path.exists(listing_save)
        if (not lalreadydone):
            dates_to_do.append(date)


print "Date to do"
print " ",dates_to_do


# for each date with missing plot files, all the plots are regenerated
for date in dates_to_do:

    yyyymm = str(date)[0:6]
    yyyy = str(date)[0:4]
    dd = str(date)[6:8]
    mm = str(date)[4:6]
    mmdd = str(date)[4:8]
    yyyymmdd = str(date)[0:8]

    month=DateSequence(int(yyyymm+'01'),int(yyyymmdd))
    print "Days in the month"
    print " ",month

    # the plots are sorted by years
    if not os.path.exists(workdir+'/'+yyyy):
        os.makedirs(workdir+'/'+yyyy)

    # draw the plots
    plot_decrease(month,yyyy,experiment_id)
    plot_gradient(month,yyyy,experiment_id)
    plot_observations(month,yyyy,experiment_id)
    plot_iterations(month,yyyy,experiment_id)
    plot_pressures(month,yyyy,experiment_id)
    plot_temperatures(month,yyyy,experiment_id)
    plot_cost_functions(month,yyyy,experiment_id)
    plot_observations_cost_functions(month,yyyy,experiment_id)
    plot_jc_cost_functions(month,yyyy,experiment_id)

################
# decadal plot #
################
if not os.path.exists(workdir+'/lastdecade'):
        os.makedirs(workdir+'/lastdecade')

# initial date of the experiment
ini_yyyy = str(initime)[0:4]
ini_mmdd = str(initime)[4:8]
# current date of the experiment
base_yyyy = str(basetime)[0:4]
base_mmdd = str(basetime)[4:8]

# compute the starting date of the current decade
initial_date=initime
final_date=basetime

while int(base_yyyy)-int(ini_yyyy)>9 :
    ini_yyyy=str(int(ini_yyyy)+10)
    initial_date=ini_yyyy+ini_mmdd
    
print "initial date for the decade = "+str(initial_date)
print "current date = "+str(final_date)


plot_cost_functions_decade(initial_date,final_date,experiment_id)
plot_pressures_decade(initial_date,final_date,experiment_id)
plot_temperatures_decade(initial_date,final_date,experiment_id)
