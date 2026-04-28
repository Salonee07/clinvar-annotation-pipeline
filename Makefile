.PHONY: help build up down logs clean git-init commit push test website

help:
	@echo "VCF ACMG Pipeline - Available commands:"
	@echo "  make build       - Build Docker image"
	@echo "  make up         - Start all services"
	@echo "  make down       - Stop all services"
	@echo "  make logs       - View container logs"
	@echo "  make clean      - Clean up containers and volumes"
	@echo "  make test       - Run tests"
	@echo "  make website    - Start website server"
	@echo "  make git-init   - Initialize git repo"
	@echo "  make commit     - Commit changes (prompts for message)"
	@echo "  make push       - Push to remote"

build:
	docker-compose build

up:
	docker-compose up -d

down:
	docker-compose down

logs:
	docker-compose logs -f

clean:
	docker-compose down -v
	rm -rf __pycache__ .pytest_cache *.pyc scripts/__pycache__
	rm -rf .nextflow work results *.log

test:
	python3 -m pytest scripts/ -v

website:
	cd website && python3 -m http.server 8000

git-init:
	git init
	git add .
	git commit -m "Initial commit: VCF ACMG Pipeline"

commit:
	@read -p "Enter commit message: " msg; \
	git add .; \
	git commit -m "$$msg"

push:
	git push -u origin main

# Docker shortcuts
docker-build: build
docker-up: up
docker-down: down
