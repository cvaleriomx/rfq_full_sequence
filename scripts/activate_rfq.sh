# Source this file from the repository root in bash or zsh.
if [ ! -f "$PWD/run_rfq.py" ]; then
    echo "Run source scripts/activate_rfq.sh from the RFQ repository root" >&2
    return 1
fi
if [ -f "$HOME/miniforge3/bin/activate" ]; then
    source "$HOME/miniforge3/bin/activate" "${RFQ_ENV:-warp_2}" || return 1
fi
export PATH="/opt/homebrew/bin:$PATH"
export PYTHONPATH="$PWD/src:$PWD/.venv/deps${PYTHONPATH:+:$PYTHONPATH}"
export MPLCONFIGDIR="$PWD/.venv/mpl"
export MPLBACKEND=Agg
