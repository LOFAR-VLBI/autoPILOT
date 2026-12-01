"""Read Slurm accounting and track cwltool or Toil job submissions."""

import logging
import os
import re
import subprocess
import time
from collections.abc import Callable
from datetime import UTC, datetime
from pathlib import Path
from typing import TextIO

logger = logging.getLogger(__name__)
# Submission messages from cwltool's sbatch and Toil's Slurm backend.
JOB_ID_PATTERN = re.compile(
    r"(?:Submitted batch job|with batch system ID \d+ queued as job) (\d+)\b"
)


def _cpu_seconds(value: str) -> float | None:
    # Slurm CPU durations can include days and fractional seconds.
    if not re.fullmatch(r"(?:\d+-)?(?:\d+:)?\d+:\d+(?:\.\d+)?", value):
        return None
    days, separator, clock = value.partition("-")
    parts = clock.split(":") if separator else days.split(":")
    seconds = sum(float(part) * 60**i for i, part in enumerate(reversed(parts)))
    return seconds + (int(days) * 86400 if separator else 0)


def _rss_bytes(value: str) -> int | None:
    # Slurm memory units are powers of 1024; this query uses K as its default.
    match = re.fullmatch(r"(\d+(?:\.\d+)?)([KMGTP]?)", value)
    if match is None:
        return None
    amount, unit = match.groups()
    return int(float(amount) * 1024 ** ("KMGTP".index(unit or "K") + 1))


def _derived_job_usage(profile: dict) -> dict:
    """Derive readable figures from this job's available accounting values."""
    usage = {}
    cpu = profile.get("total_cpu_time_used_seconds")
    wall = profile.get("job_wall_time_seconds")
    cpus = profile.get("allocated_cpu_count")
    # CPU time sums work across CPUs; wall time measures elapsed job time.
    # Allocated CPU-seconds are wall time multiplied by the reserved CPU count.
    if cpu is not None:
        usage["cpu_hours_used"] = round(cpu / 3600, 2)
    if wall is not None and cpus is not None:
        usage["allocated_cpu_hours"] = round(wall * cpus / 3600, 2)
    if wall is not None and wall > 0 and cpu is not None:
        usage["average_cpu_count_used"] = round(cpu / wall, 2)
        if cpus is not None and cpus > 0:
            usage["cpu_utilisation_percent"] = round(100 * cpu / (wall * cpus), 2)
    # Keep readable GiB values alongside the raw byte counts.
    for kind in ("requested", "allocated"):
        memory = profile.get(f"{kind}_memory_bytes")
        if memory is not None:
            usage[f"{kind}_memory_gib"] = round(memory / 1024**3, 2)
    peak = profile.get("peak_task_resident_memory_bytes")
    if peak is not None:
        usage["peak_task_resident_memory_gib"] = round(peak / 1024**3, 2)
    # Compare runtime with the requested limit; report queue waiting separately.
    limit = profile.get("job_wall_time_limit_minutes")
    if wall is not None and limit is not None and limit > 0:
        usage["wall_time_limit_used_percent"] = round(100 * wall / (60 * limit), 2)
    submitted = profile.get("job_submitted_at_utc")
    started = profile.get("job_started_at_utc")
    if submitted is not None and started is not None:
        usage["queue_wait_seconds"] = (
            datetime.fromisoformat(started) - datetime.fromisoformat(submitted)
        ).total_seconds()
    return usage


def get_resource_summary(profiles: list[dict]) -> dict:
    """Summarise this attempt without treating absent accounting as zero use."""
    cpu_jobs = [
        profile
        for profile in profiles
        if "cpu_utilisation_percent" in profile.get("derived_usage", {})
    ]
    cpu_time_jobs = [
        profile
        for profile in profiles
        if profile.get("total_cpu_time_used_seconds") is not None
    ]
    allocation_jobs = [
        profile
        for profile in profiles
        if profile.get("allocated_cpu_count") is not None
        and profile.get("job_wall_time_seconds") is not None
    ]
    peaks = [
        profile["peak_task_resident_memory_bytes"]
        for profile in profiles
        if "peak_task_resident_memory_bytes" in profile
    ]
    # Coverage counts distinguish missing accounting from known zero usage.
    summary = {
        "recorded_slurm_job_count": len(profiles),
        "jobs_with_cpu_utilisation": len(cpu_jobs),
        "jobs_with_cpu_time": len(cpu_time_jobs),
        "jobs_with_cpu_allocation": len(allocation_jobs),
        "jobs_with_peak_memory": len(peaks),
    }
    # Publish each whole-attempt total only when all jobs have its inputs.
    # Allocation totals can still be known when measured CPU time is missing.
    if cpu_time_jobs and len(cpu_time_jobs) == len(profiles):
        cpu = sum(profile["total_cpu_time_used_seconds"] for profile in cpu_time_jobs)
        summary["cpu_hours_used"] = round(cpu / 3600, 2)
    if allocation_jobs and len(allocation_jobs) == len(profiles):
        capacity = sum(
            profile["allocated_cpu_count"] * profile["job_wall_time_seconds"]
            for profile in allocation_jobs
        )
        summary["allocated_cpu_hours"] = round(capacity / 3600, 2)
    if cpu_jobs and len(cpu_jobs) == len(profiles):
        # Weight by allocated CPU-seconds rather than averaging job percentages.
        summary["cpu_utilisation_percent"] = round(100 * cpu / capacity, 2)
    if peaks:
        # Peaks from separate jobs need not coincide, so do not sum them.
        summary["highest_reported_task_resident_memory_gib"] = round(
            max(peaks) / 1024**3, 2
        )
    return summary


def get_job_profiles(job_ids: list[str]) -> list[dict]:
    """Read accounting without making absent accounting fail the science step."""
    ids = list(dict.fromkeys(job_ids))
    profiles = {job_id: {"slurm_job_id": job_id} for job_id in ids}
    step_cpu = {job_id: {} for job_id in ids}
    # Toil can submit many worker jobs; query them in bounded batches.
    for start in range(0, len(ids), 100):
        batch = ids[start : start + 100]
        try:
            accounting = subprocess.run(
                [
                    "sacct",
                    "--jobs",
                    ",".join(batch),
                    "--noheader",
                    "--parsable2",
                    "--units=K",
                    (
                        "--format=JobIDRaw,State,ElapsedRaw,AllocCPUS,TotalCPU,MaxRSS,"
                        "ReqCPUS,ReqTRES,TimelimitRaw,AllocTRES,NNodes,Account,Partition,ExitCode,"
                        "Cluster,NodeList,Submit,Start,End"
                    ),
                ],
                capture_output=True,
                text=True,
                check=True,
                timeout=10,
                # sacct timestamps have no offset; request UTC for this process.
                env=dict(os.environ, TZ="UTC", SLURM_TIME_FORMAT="standard"),
            )
        except (OSError, subprocess.SubprocessError) as error:
            logger.warning("Slurm profiling unavailable: %s", error)
            break
        for line in accounting.stdout.splitlines():
            columns = [value.strip() for value in line.split("|")]
            if len(columns) != 19:
                continue
            (
                row_id,
                state,
                elapsed,
                cpus,
                total_cpu,
                max_rss,
                requested_cpus,
                requested_tres,
                time_limit,
                allocated_tres,
                nodes,
                account,
                partition,
                exit_code,
                cluster,
                node_list,
                submitted,
                started,
                ended,
            ) = columns
            job_id, _, step = row_id.partition(".")
            # Allocation rows describe the job; .batch/.0 rows describe its steps.
            # Exclude Slurm's extern step from the processing measurements.
            if job_id not in batch or step == "extern":
                continue
            profile = profiles[job_id]
            cpu = _cpu_seconds(total_cpu)
            rss = _rss_bytes(max_rss)
            # MaxRSS is the largest task RSS, not summed memory across tasks.
            if rss is not None:
                profile["peak_task_resident_memory_bytes"] = max(
                    rss, profile.get("peak_task_resident_memory_bytes", 0)
                )
            if step:
                if cpu is not None:
                    step_cpu[job_id][step] = cpu
                continue
            if cpu is not None:
                profile["total_cpu_time_used_seconds"] = cpu
            for key, value in (
                ("job_wall_time_seconds", elapsed),
                ("allocated_cpu_count", cpus),
                ("requested_cpu_count", requested_cpus),
                ("job_wall_time_limit_minutes", time_limit),
                ("allocated_node_count", nodes),
            ):
                if value.isdecimal():
                    profile[key] = int(value)
            for key, value in (
                ("slurm_job_state", state),
                ("slurm_account", account),
                ("slurm_partition", partition),
                ("slurm_exit_code", exit_code),
                ("slurm_cluster", cluster),
                ("slurm_node_list", node_list),
            ):
                if value:
                    profile[key] = value
            for key, value in (
                ("job_submitted_at_utc", submitted),
                ("job_started_at_utc", started),
                ("job_ended_at_utc", ended),
            ):
                if value not in {"", "Unknown", "None"}:
                    profile[key] = (
                        datetime.fromisoformat(value)
                        .replace(tzinfo=UTC)
                        .isoformat()
                    )
            # TRES lists resources such as cpu=32,mem=262144000K,node=1.
            # Normalise all memory measurements to integer byte counts.
            for kind, tres in (
                ("requested", requested_tres),
                ("allocated", allocated_tres),
            ):
                for resource in tres.split(","):
                    key, _, value = resource.partition("=")
                    if key == "mem":
                        memory = _rss_bytes(value)
                        if memory is not None:
                            profile[f"{kind}_memory_bytes"] = memory
                    elif kind == "requested" and key == "node" and value.isdecimal():
                        profile["requested_node_count"] = int(value)
    for job_id, profile in profiles.items():
        # Use either the job's CPU total or its step totals, never both.
        if not profile.get("total_cpu_time_used_seconds") and step_cpu[job_id]:
            profile["total_cpu_time_used_seconds"] = sum(step_cpu[job_id].values())
        usage = _derived_job_usage(profile)
        if usage:
            profile["derived_usage"] = usage
    return list(profiles.values())


def get_log_job_profiles(
    logs: list[Path], started_at: str, known_job_ids: list[str] | None = None
) -> list[dict]:
    """Find cwltool or Toil job IDs in logs written by this attempt."""
    started = datetime.fromisoformat(started_at).timestamp()
    job_ids = list(known_job_ids or [])
    for path in logs:
        try:
            # A failure before log creation must not reuse a previous attempt's log.
            if path.stat().st_mtime < started:
                continue
            with path.open() as stream:
                job_ids.extend(
                    match.group(1)
                    for line in stream
                    for match in JOB_ID_PATTERN.finditer(line)
                )
        except (OSError, UnicodeError) as error:
            logger.warning("Could not read Slurm job IDs from %s: %s", path, error)
    return get_job_profiles(job_ids)


def run_with_job_tracking(
    command: str,
    stdout: TextIO,
    stderr: TextIO,
    on_job_submitted: Callable[[str], None],
) -> subprocess.CompletedProcess:
    """Follow submission lines without changing the launcher's log file offsets."""
    seen = set()
    # exec makes the launcher the process we terminate if tracking is interrupted.
    with subprocess.Popen(
        "exec " + command, shell=True, text=True, stdout=stdout, stderr=stderr
    ) as process:
        try:
            # Separate read handles leave the launcher's write offsets untouched.
            with open(stdout.name) as out, open(stderr.name) as err:
                running = True
                while running:
                    # Drain the final log output once more after the launcher exits.
                    running = process.poll() is None
                    for stream in (out, err):
                        while True:
                            position = stream.tell()
                            line = stream.readline()
                            if not line or (running and not line.endswith("\n")):
                                # Retry partial lines later to avoid truncated job IDs.
                                stream.seek(position)
                                break
                            for match in JOB_ID_PATTERN.finditer(line):
                                job_id = match.group(1)
                                if job_id not in seen:
                                    on_job_submitted(job_id)
                                    seen.add(job_id)
                    if running:
                        time.sleep(1)
        except BaseException:
            process.kill()
            raise
    return subprocess.CompletedProcess(command, process.returncode)
