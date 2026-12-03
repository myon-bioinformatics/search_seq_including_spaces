FROM python:3.13-slim
WORKDIR /app
COPY *.py ./
COPY seqlib ./seqlib
USER 65534:65534
EXPOSE 8765
CMD ["python", "-S", "ssis.py", "service", "http", "--host", "0.0.0.0"]
