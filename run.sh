# conda /mnt/gpfs/Users/lilei/software/miniconda3/bin/activate /mnt/gpfs/Users/lilei/software/miniconda3/envs/nextflow/
# nextflow -c /mnt/gpfs/Users/lilei/pipeline/WGS/nextflow.config run -params-file test.yaml /mnt/gpfs/Users/lilei/pipeline/WGS/WGS_pipe_v0.1.nf -bg -with-trace -resume

conda activate nextflow/
# nextflow run HTS_dev.nf -c nextflow.config -preview
# nextflow -c /mnt/gpfs/Users/yangjinxurong/projects/WGS/Hypertension/text.nextflow.config run -params-file test.yaml /mnt/gpfs/Users/yangjinxurong/projects/WGS/Hypertension/HTS_dev.nf -bg -with-trace -resume

nextflow -c /mnt/gpfs/Users/yangjinxurong/projects/WGS/Hypertension/nextflow.config run -params-file /mnt/gpfs/Users/yangjinxurong/projects/WGS/Hypertension/NA12878.yaml /mnt/gpfs/Users/yangjinxurong/projects/WGS/Hypertension/HTS_dev.nf -bg -with-trace -resume -with-report report.html -with-timeline timeline.html
# tmux new -s swgs 
# ctrl+b d
# tmux a -t <session_name>
