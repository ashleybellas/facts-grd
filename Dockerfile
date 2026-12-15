FROM python:3.12-slim-bookworm
COPY --from=ghcr.io/astral-sh/uv:0.13.15 /uv /uvx /bin/

# Where we're installing this module.
ARG APP_HOME="/opt/facts-grd"

WORKDIR ${APP_HOME}
COPY . .

# Install the application dependencies into a local virtual environment, compiling to bytecode.
RUN uv sync --frozen --no-cache --no-dev --compile-bytecode --python /usr/local/bin/python

# Easily run commands from the environment just created.
ENV PATH="${APP_HOME}/.venv/bin:$PATH"

# Use custom user/group so container not run with root permissions.
USER 9876:9876
ENTRYPOINT ["facts-grd"]
