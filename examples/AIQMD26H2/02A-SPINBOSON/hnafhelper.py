import os, sys
import numpy as np

taskDict = {}

def parseLog(logFile):

    """
    Parse the log file and extract relevant information.
    """

    if not os.path.exists(logFile):
        print(f"Log file {logFile} does not exist.")
        return

    with open(logFile, 'r') as f:
        
        # Search "Title" line
        for line in f:
            if "Title" in line:
                taskDict['Title'] = line.split()[1].strip()
                break
        
        # Search "Output" line
        for line in f:
            if "Output" in line:
                taskDict['Output'] = line.split()[1].strip()
                break
        
        # Search "Number_of_trajectories" line
        for line in f:
            if "Number_of_trajectories" in line:
                taskDict['number_of_trajectories'] = int(line.split()[1].strip())
                break
        
        # Search "Time_step" line
        for line in f:
            if "Time_step" in line:
                taskDict['Time_step'] = float(line.split()[1].strip())
                break
        
        # Search "Number_of_steps_per_sample" line
        for line in f:
            if "Number_of_steps_per_sample" in line:
                taskDict['Number_of_steps_per_sample'] = int(line.split()[1].strip())
                break
        
        # Search "Number_of_samples" line
        for line in f:
            if "Number_of_samples" in line:
                taskDict['Number_of_samples'] = int(line.split()[1].strip())
                break
        
        # Search the "Number_of_TCFs" line
        for line in f:
            if "Number_of_TCFs" in line:
                taskDict['Number_of_TCFs'] = int(line.split()[1].strip())
                break
        
        # For each TCF, search for "TCF" line and the adjacent "TCF_.._index" line
        taskDict['TCFs'] = []
        taskDict['TCF_WList'] = []
        for line in f:
            if "TCF_" in line and "_index" not in line:
                tcf_info = line.split()[1].strip()
                taskDict['TCFs'].append(tcf_info)
                
                if taskDict['TCFs'][-1] in ["triangle_window", "hill_window", "x2_window"]:
                    taskDict['TCF_WList'].append("W") # Window-based
                elif taskDict['TCFs'][-1] in ["nuclear", "nuclear_theta"]:
                    taskDict['TCF_WList'].append("A") # Window-affected
                else:
                    taskDict['TCF_WList'].append("N") # No special treatment
            if "System phase" in line:
                break
        taskDict['TCF_size'] = []
        taskDict['TCF_size'].append(0) 

        # Search the "Number_of_electronic_states" line
        for line in f:
            if "Number_of_electronic_states" in line:
                taskDict['Number_of_electronic_states'] = int(line.split()[1].strip())
                break
        
        # Search the "Number_of_nuclear_DOFs" line
        for line in f:
            if "Number_of_nuclear_DOFs" in line:
                taskDict['Number_of_nuclear_DOFs'] = int(line.split()[1].strip())
                break

        # Search the line next to "listTCFSize"
        # That is
        # "listTCFSize"
        # "9"
        # We want to get the "9" and append it to taskDict['TCF_size']
        for line in f:
            print(line)
            if "listTCFSize" in line:
                size_line = next(f)
                taskDict['TCF_size'].extend([int(ii) for ii in size_line.split()])
                break
        
        
    return taskDict

def loadData():
    print(taskDict)
    """
    Load data from the output file specified in the taskDict.
    """

    if 'Output' not in taskDict:
        print("Output file not specified in taskDict.")
        return

    outputFile = taskDict['Output']
    
    if not os.path.exists(outputFile):
        print(f"Output file {outputFile} does not exist.")
        return

    timeList = np.arange(0, taskDict['Number_of_samples'] * taskDict['Time_step'] * taskDict['Number_of_steps_per_sample'], taskDict['Time_step'] * taskDict['Number_of_steps_per_sample'])
    print(f"Time list generated with {len(timeList)} points.")
    # data = np.fromfile(outputFile, dtype=np.float64).reshape(len(timeList), -1)
    data_raw = np.fromfile(outputFile, dtype=np.float64).reshape(len(timeList), -1)
    print(data_raw.shape)
    data = {}
    isWindow = False
    for i in range(len(taskDict['TCFs'])):
        if i == 0:
            if taskDict['TCF_WList'][i] == "W":
                isWindow = True

                data[taskDict['TCFs'][0]] = data_raw[:, taskDict['TCF_size'][0]+1:taskDict['TCF_size'][1]] / data_raw[:,taskDict['TCF_size'][1]][:,np.newaxis]
            else:
                data[taskDict['TCFs'][0]] = data_raw[:, taskDict['TCF_size'][0]+1:taskDict['TCF_size'][1]+1]
        
        else:
            if taskDict['TCF_WList'][i] == "A" and isWindow:
                data[taskDict['TCFs'][i]] = data_raw[:, taskDict['TCF_size'][i]+1:taskDict['TCF_size'][i+1]+1] / data_raw[:,taskDict['TCF_size'][1]][:,np.newaxis]
            else:
                data[taskDict['TCFs'][i]] = data_raw[:, taskDict['TCF_size'][i]+1:taskDict['TCF_size'][i+1]+1]

    return timeList, data