#!/usr/bin/env bash
# Slurm on one machine: this computer is both the controller and the only compute node, and its
# NVIDIA GPUs are a resource that jobs queue for. Run it with
#     sudo bash scripts/slurm/install.sh [MB]
# where MB is the memory kept back for the desktop and for programs run outside Slurm (default
# 24576). Run it again to change that. It installs the Ubuntu packages, writes
# /etc/slurm/{slurm,cgroup,gres}.conf from the detected hardware, starts the daemons and runs
# test jobs. Then, as yourself:
#     sinfo                                   # the node and its state
#     sbatch --cpus-per-task=4 --wrap="..."   # queue a job; squeue lists the queue
#     srun --gres=gpu:1 nvidia-smi            # a job that holds a GPU
# A job sees only the cores, memory and GPUs it asked for. Slurm does not see programs started
# outside it, such as one already using the GPU: they share the machine with the jobs.
# slurmctld listens on port 6817 of every network interface and answers only requests signed
# with this machine's munge key. Daemon logs are in /var/log/slurm. If the NVIDIA driver fails
# to load, slurmd will not start: run this again to leave the GPU out.
# Undo: sudo apt purge --autoremove slurm-wlm slurmd slurmctld slurm-client \
#           slurm-wlm-basic-plugins munge
set -euo pipefail
[ "$(id -u)" = 0 ] || { echo "Run as root: sudo bash $0" >&2; exit 1; }
reserve_mb=${1:-24576}
[[ $reserve_mb =~ ^[0-9]+$ ]] || { echo "Give the memory to keep back in MB, as in 24576" >&2; exit 1; }

apt-get update
DEBIAN_FRONTEND=noninteractive apt-get install -y slurm-wlm munge

# slurmd -C describes this machine as a node line: CPUs, sockets, cores, threads and memory.
hw=$(slurmd -C | grep -m1 '^NodeName=')
node=$(hostname -s)
[ "${hw%% *}" = "NodeName=$node" ] || { echo "slurmd -C names another host: $hw" >&2; exit 1; }
total=$(grep -o 'RealMemory=[0-9]*' <<<"$hw" | cut -d= -f2)
cpus=$(grep -o ' CPUs=[0-9]*' <<<"$hw" | cut -d= -f2)
mem=$((total - reserve_mb))
((mem >= 1024 * cpus)) || { echo "Keeping $reserve_mb MB leaves jobs under 1 GB per CPU" >&2; exit 1; }
shopt -s nullglob
gpus=(/dev/nvidia[0-9]*)

# Keep a copy of any file this script did not write itself.
write() {
    local file=/etc/slurm/$1
    if [ -f "$file" ] && ! grep -q 'scripts/slurm/install.sh' "$file"; then cp "$file" "$file.orig"; fi
    cat >"$file"
}
mkdir -p /etc/slurm

write slurm.conf <<EOF
# Written by scripts/slurm/install.sh for one machine. Run it again instead of editing.
ClusterName=local
SlurmctldHost=$node
SlurmUser=slurm
AuthType=auth/munge
StateSaveLocation=/var/lib/slurm/slurmctld
SlurmdSpoolDir=/var/lib/slurm/slurmd
SlurmctldPidFile=/run/slurmctld/slurmctld.pid
SlurmdPidFile=/run/slurm/slurmd.pid
SlurmctldLogFile=/var/log/slurm/slurmctld.log
SlurmdLogFile=/var/log/slurm/slurmd.log
# No mail is set up.
MailProg=/bin/true
# Jobs get whole cores and their share of memory, enforced by cgroups (cgroup.conf). A job that
# does not ask for memory gets $((mem / cpus)) MB per CPU.
SelectType=select/cons_tres
SelectTypeParameters=CR_Core_Memory
ProctrackType=proctrack/cgroup
TaskPlugin=task/cgroup,task/affinity
DefMemPerCPU=$((mem / cpus))
GresTypes=gpu
# Bring the node back after a reboot without a manual resume.
ReturnToService=2
${hw/RealMemory=$total/RealMemory=$mem}${gpus:+ Gres=gpu:${#gpus[@]}} State=UNKNOWN
PartitionName=main Nodes=ALL Default=YES MaxTime=INFINITE State=UP
EOF

write cgroup.conf <<EOF
# Written by scripts/slurm/install.sh. Each job is held to the cores, memory and GPUs it asked
# for. It cannot swap, so a job that outgrows its memory stops instead of slowing the machine.
ConstrainCores=yes
ConstrainRAMSpace=yes
ConstrainSwapSpace=yes
ConstrainDevices=yes
EOF

{
    echo "# Written by scripts/slurm/install.sh. One line per GPU; jobs ask with --gres=gpu:1."
    for gpu in "${gpus[@]}"; do echo "Name=gpu File=$gpu"; done
} | write gres.conf

systemctl enable --now munge
systemctl enable slurmctld slurmd
systemctl restart slurmctld slurmd

# Wait for slurmd to register. Until it answers, sinfo marks the state with a *.
state=
for _ in $(seq 30); do
    state=$(sinfo -h -n "$node" -o %T 2>/dev/null || true)
    [[ $state =~ ^(idle|mixed|allocated|completing|drained|draining)$ ]] && break
    sleep 1
done
sinfo -N -o "%N %T %c CPUs %m MB %G" || true
case $state in
    idle | mixed | allocated | completing) ;;
    drained | draining)
        sinfo -R || true
        echo "The node is drained for the reason above. When that is fixed:" \
            "sudo scontrol update nodename=$node state=resume" >&2
        exit 1 ;;
    *)
        echo "The node did not come up. See /var/log/slurm/slurmctld.log and slurmd.log" >&2
        exit 1 ;;
esac

user=${SUDO_USER:-root}
if [ -n "$(squeue -h 2>/dev/null)" ]; then
    echo "Jobs are queued or running, so no test jobs were run."
else
    echo "Test jobs as $user:"
    sudo -u "$user" timeout 60 srun -J test hostname
    if ((${#gpus[@]})); then
        sudo -u "$user" timeout 60 srun -J test --gres=gpu:1 nvidia-smi -L
        out=$(sudo -u "$user" timeout 60 srun -J test nvidia-smi -L 2>&1 || true)
        if grep -q '^GPU ' <<<"$out"; then
            echo "Warning: a job without --gres can still use the GPU." >&2
        else
            echo "A job without --gres sees no GPU, as intended: ${out%%$'\n'*}"
        fi
    fi
fi
echo "Slurm is ready: $cpus CPUs, $mem MB and ${#gpus[@]} GPU(s) for jobs."
