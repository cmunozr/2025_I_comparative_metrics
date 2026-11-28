# GPU instructions

## 0. Pre-Execution Setup
Establish what server you will use and how many GPUs are available to work with, you will need a string and a number to use in step 1, ex: "kingma", 2 (gpus)

## 0.1 Environment Preparation & Driver Fixes
*(Note: If the lab updates the host Ubuntu version, delete and completely recreate this virtual environment).*

Create the virtual environment on the Linux GPU server. Its absolute path must match `run_config$server$python_env` in `code/config_model.R`. The R preparation script writes that value into each generated `_run_gpu_*.sh` script, which sources `$PYTHON_ENV/bin/activate` before running Python. Set `run_config$server$nohup_dir` to a writable server directory for the run logs as well.

#### A. Initialize and upgrade virtual environment
```bash
cd ~/Documents
python -m venv hmsc-venv
source hmsc-venv/bin/activate
python --version
python -m pip install --upgrade pip
```

#### B. Install Hmsc-HPC framework and requirements
```bash
python -m pip install git+https://github.com/hmsc-r/hmsc-hpc.git@2ba65f2490ca9fb5868332123dcd9f57ce63a124
python -m pip install tensorflow-probability==0.24.0
```

#### C. FIX: Install native CUDA capabilities for TensorFlow
```bash
python -m pip install tensorflow[and-cuda]
export TF_CPP_MIN_LOG_LEVEL=0
python -c "import tensorflow as tf; print('Available GPUs:', tf.config.list_physical_devices('GPU'))"
```

It should show something like:

```bash
Available GPUs: [PhysicalDevice(name='/physical_device:GPU:0', device_type='GPU')]
```

If not proceed to D and E otherwise go to F

#### D. FIX: If TensorFlow fails to find the GPU (empty list) or throws "Cannot dlopen" errors:

```bash
nano ~/Documents/hmsc-venv/bin/activate
```

Scroll to the bottom and paste at the end the following


```nano
# -------------------------------------------------------------------
VIRTUAL_ENV_BASE_PATH="$HOME/Documents/hmsc-venv"
PY_LIB_PATH=$(dirname $(find "$VIRTUAL_ENV_BASE_PATH/lib" -maxdepth 2 -name "site-packages" | head -n 1))

# Inject nested nvidia library folders into the system linker path
if [ -d "$PY_LIB_PATH/site-packages/nvidia" ]; then
    export LD_LIBRARY_PATH="$PY_LIB_PATH/site-packages/nvidia/cuda_nvcc/lib:$PY_LIB_PATH/site-packages/nvidia/cuda_runtime/lib:$PY_LIB_PATH/site-packages/nvidia/cublas/lib:$PY_LIB_PATH/site-packages/nvidia/cudnn/lib:$PY_LIB_PATH/site-packages/nvidia/cufft/lib:$PY_LIB_PATH/site-packages/nvidia/curand/lib:$PY_LIB_PATH/site-packages/nvidia/cusolver/lib:$PY_LIB_PATH/site-packages/nvidia/cusparse/lib:$PY_LIB_PATH/site-packages/nvidia/nccl/lib:$PY_LIB_PATH/site-packages/nvidia/nvtx/lib:$LD_LIBRARY_PATH"
fi
# -------------------------------------------------------------------
```

(Press Ctrl+O to save, Enter to confirm, Ctrl+X to close nano)

#### E. Reload the environment to load the updated linker script and Verify GPU visibility
```bash
deactivate
source hmsc-venv/bin/activate
python -c "import tensorflow as tf; print('Available GPUs:', tf.config.list_physical_devices('GPU'))"
```

#### F. Verify Hmsc-HPC framework
```bash
export TF_CPP_MIN_LOG_LEVEL=0
python -c "import hmsc; print('Hmsc installed successfully.')"
pip show hmsc
```

#### G. Record the GPU environment

On the GPU server used for the analysis, activate the virtual environment and run:

```bash
{
  date -Is
  uname -a
  python --version
  python -m pip freeze --all
  nvidia-smi
} > gpu-environment-linux.txt 2>&1
```

Developer: copy `gpu-environment-linux.txt` into the repository and commit it. It records the Python packages, Hmsc-HPC revision, and GPU host details used for the analysis.

Maintainer: Update it if you change the environment.

Reviewer: use it as a reference when setting up their own GPU environment.

## 1. Local Initialization

Prepare the model RDS files and generate the GPU shell scripts locally by running:
`code/S02a_fit_models_gpu.R`

## 2. Server Data Transfer

Using FileZilla, copy the folder containing the generated model scripts and `.rds` targets to the server. Ensure they land in the target directory configured in R script.

## 3. Make them executable in linux

Move to the directory where you copied the scripts and make them executable:
```bash
cd ~/Documents  # Change this to the directory where you copied the scripts.
chmod +x ./*_run_gpu_*.sh
# Example: chmod +x ./fbs_M003_run_gpu_*.sh
```

## 4. Run 

From the directory containing the scripts, run:

```bash
nohup ./*_run_gpu_0.sh &
nohup ./*_run_gpu_1.sh &
```

## 5. Wait

Wait until the runs finish, review the `nohup_chains` logs, and transfer the results to the local computer. Import the chains into the Hmsc model using:
`code/S02b_fit_models_gpu_import_posterior.R`
