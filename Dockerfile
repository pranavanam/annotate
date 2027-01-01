# syntax=docker/dockerfile:1
# varanno: command line and HTTP API. Source bundles are data, not part of the
# image: mount them at /bundles. Runs are written to /data.
FROM python:3.12-slim
ENV PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 VARANNO_BUNDLES=/bundles VARANNO_DATA=/data
WORKDIR /app
COPY pyproject.toml README.md ./
COPY varanno ./varanno
# Behind a TLS-inspecting proxy, pass its CA for the build only:
#   docker build --secret id=ca,src=/path/to/ca.crt --build-arg HTTPS_PROXY=... .
RUN --mount=type=secret,id=ca,required=false \
    if [ -f /run/secrets/ca ]; then export PIP_CERT=/run/secrets/ca; fi; \
    pip install --no-cache-dir ".[api]" && useradd --system --uid 10001 varanno && mkdir /data /bundles && chown varanno /data
USER varanno
VOLUME ["/bundles", "/data"]
EXPOSE 8000
HEALTHCHECK --interval=30s --timeout=5s CMD python -c "import urllib.request,sys; sys.exit(0 if urllib.request.urlopen('http://127.0.0.1:8000/health', timeout=4).status == 200 else 1)"
CMD ["uvicorn", "varanno.api:app", "--host", "0.0.0.0", "--port", "8000"]
